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

def spherical_areas(data):
    """Areas on the unit sphere of the cells of a lon-lat (degrees) polygonal mesh.

    Each polygon is split into a fan of spherical triangles, whose areas are their
    spherical excesses. Cells that collapse on the sphere (map edge at a pole) get 0.
    """
    lon, lat = np.deg2rad(vtk_to_numpy(data.GetPoints().GetData())[:, :2].astype(float)).T
    xyz = np.column_stack((np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)))
    offsets = vtk_to_numpy(data.GetPolys().GetOffsetsArray())
    points = vtk_to_numpy(data.GetPolys().GetConnectivityArray())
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
