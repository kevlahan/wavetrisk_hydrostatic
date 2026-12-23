import os
import sys
import fnmatch
import numpy as np
import math
import vtk
import tarfile
from vtk.util.numpy_support import vtk_to_numpy, numpy_to_vtk

# Contains various useful functions

def safe_extract(tar, path=".", members=None):
    # Safely extract files, ensuring no files are extracted outside the target directory.

    for member in tar.getmembers():
        if not os.path.abspath(os.path.join(path, member.name)).startswith(os.path.abspath(path)):
            raise Exception(f"Unsafe extraction attempt: {member.name}")
    tar.extractall(path, members, filter="data")
    
def untar_files (file):
    # Untars time t data

    directory = os.getcwd()
    output_directory = directory
    
    tar_path = os.path.join(directory, file)
    try:
        with tarfile.open(tar_path, 'r:*') as tar:
            safe_extract(tar, path=output_directory)
    except tarfile.TarError as e:
        print(f"    Error extracting {file}: {e}")
    except Exception as e:
        print(f"    Security issue extracting {file}: {e}")

def Calculate (data_cells, field, formula, result_name) :
    # Computes formula applied to the specified field the data_cells
    field_array = data_cells.GetArray(field)

    newDA = vtk.vtkFloatArray()
    newDA.DeepCopy(field_array)
    
    numTuples = newDA.GetNumberOfTuples()
    for i in range(numTuples) :
        v = newDA.GetValue(i)
        newDA.SetValue(i, eval(formula))
        
    newDA.SetName(result_name)
    data_cells.AddArray(newDA)

def rms_sum (arr):
    # Vector rms
    return np.sqrt(np.mean(np.square(arr)))

def delete_files(pattern) :
    # Deletes all files in current directory matching the given pattern.

    directory = os.getcwd()
    
    for filename in os.listdir(directory):
        if fnmatch.fnmatch(filename, pattern):
            file_path = os.path.join(directory, filename)
            try:
                os.remove(file_path)
            except Exception as e:
                print(f"Failed to delete {file_path}: {e}")

def fan_areas(xyz, cells):
    """Areas on the unit sphere of polygons with vertices xyz (unit vectors).

    cells is a vtkCellArray. Each polygon is split into a fan of spherical triangles,
    whose areas are their spherical excesses; cells that collapse on the sphere get 0.
    """
    offsets = vtk_to_numpy(cells.GetOffsetsArray())
    points = vtk_to_numpy(cells.GetConnectivityArray())
    start, size = offsets[:-1], np.diff(offsets)
    def dot(p, q):
        return np.einsum("ij,ij->i", p, q)
    area = np.zeros(len(size))
    for j in range(1, size.max(initial=0) - 1):
        cell = np.flatnonzero(size > j + 1)
        a, b, c = (xyz[points[start[cell] + n]] for n in (0, j, j + 1))
        area[cell] += 2 * np.arctan2(dot(a, np.cross(b, c)), 1 + dot(a, b) + dot(b, c) + dot(c, a))
    area = np.abs(area)
    area[area < 1e-14] = 0.0
    return area


def lonlat_to_xyz(lon_lat):
    lon, lat = np.deg2rad(np.asarray(lon_lat, dtype=float)[:, :2]).T
    return np.column_stack((np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)))


def spherical_areas(data):
    """Areas on the unit sphere of the cells of a lon-lat (degrees) polygonal mesh.

    Each polygon is split into a fan of spherical triangles, whose areas are their
    spherical excesses. Cells that collapse on the sphere (map edge at a pole) get 0.
    """
    return fan_areas(lonlat_to_xyz(vtk_to_numpy(data.GetPoints().GetData())), data.GetPolys())


def is_lonlat(data):
    """True for a mesh in lon-lat degrees (z = 0), False for a mesh on the sphere in x, y, z."""
    p = vtk_to_numpy(data.GetPoints().GetData())
    return (np.abs(p[:, 2]).max(initial=0) == 0 and np.abs(p[:, 0]).max(initial=0) <= 360
            and np.abs(p[:, 1]).max(initial=0) <= 90)


def sphere_cell_areas(data):
    """Areas on the unit sphere of the cells of a vtkPolyData or vtkUnstructuredGrid of
    polygons, in lon-lat degrees (xyz2lonlat.py) or in x, y, z on the sphere (WaveTRISK
    exports). Multiply by the radius squared for physical areas."""
    p = vtk_to_numpy(data.GetPoints().GetData()).astype(float)
    if is_lonlat(data):
        xyz = lonlat_to_xyz(p)
    else:
        xyz = p / np.linalg.norm(p, axis=1)[:, None]
    cells = data.GetPolys() if data.IsA("vtkPolyData") else data.GetCells()
    if cells.GetNumberOfCells() != data.GetNumberOfCells():
        raise ValueError("the mesh has cells that are not polygons")
    return fan_areas(xyz, cells)


def sphere_point_areas(data, cell_area=None):
    """Area of each point: each cell gives an equal share of its area to its vertices."""
    if cell_area is None:
        cell_area = sphere_cell_areas(data)
    cells = data.GetPolys() if data.IsA("vtkPolyData") else data.GetCells()
    offsets = vtk_to_numpy(cells.GetOffsetsArray())
    size = np.diff(offsets)
    share = np.repeat(np.divide(cell_area, size, out=np.zeros(len(size)), where=size > 0), size)
    return np.bincount(vtk_to_numpy(cells.GetConnectivityArray()), weights=share,
                       minlength=data.GetNumberOfPoints())


def extract_band_with_area(data, lat1, lat2):
    """Cells between latitudes lat1 and lat2, with their spherical areas as cell data "Area"."""
    # --- normalize zonal region ---
    if lat1 > lat2:
        lat1, lat2 = lat2, lat1

    # --- extract zonal region ---
    xmin, xmax, ymin, ymax, zmin, zmax = data.GetBounds()
    lo, hi = max(lat1, ymin), min(lat2, ymax)

    box = vtk.vtkBox()
    box.SetBounds(xmin, xmax, lo, hi, zmin, zmax)

    ext = vtk.vtkExtractPolyDataGeometry()
    ext.SetInputData(data)
    ext.SetImplicitFunction(box)
    ext.ExtractInsideOn()
    ext.ExtractBoundaryCellsOn()
    ext.Update()
    band = ext.GetOutput()

    # --- add per-cell spherical areas (works for polygonal polydata) ---
    if band.GetNumberOfPolys() != band.GetNumberOfCells():
        raise ValueError("Expected only polygonal cells")
    area = numpy_to_vtk(spherical_areas(band), deep=True)
    area.SetName("Area")
    band.GetCellData().AddArray(area)

    return band
