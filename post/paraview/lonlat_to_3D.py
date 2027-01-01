# Usage example (serial): python lonlat_to_3D.py SimpleJ5Z30 y 5 5 30 y fall 163 168
# Usage example (mpi):    srun -n 30 python -m mpi4py lonlat_to_3D.py SimpleJ5Z30 y 5 5 30 y fall 163 168 --step-days 5
#                         srun -n 30 python -m mpi4py lonlat_to_3D.py SimpleJ5Z30 y 5 5 30 n 163 168 --step-days 5
#    
#    Generates a 3D and zonal/meridional projections from a series of vtk layers.
#
#    Data has dimensions N x N/2 x NZ, where NZ is the number of vertical layers.
#    The vertical coordinate is P/Ps.
#
#    (1) vtkPoints are a concatenated array of vtkPoints
#    (2) vtkCell are constructed by joining the two 2D cells in adjacent layers to produce a vtkWedge prism.
#    (3) vtkCellData are computed as the average of the values from the two 2D cells in adjacent layers.  
#
# Author: Weiguang Guan and Nicholas Kevlahan (McMaster University)
# Date : Last revision 2025-12-17 (Nicholas Kevlahan)

import csv, os, sys, glob, re, argparse, textwrap
from utilities import *
from contextlib import suppress
from itertools import groupby
import numpy as np
import vtk
import subprocess
import tarfile
from tempfile import NamedTemporaryFile, TemporaryDirectory
from vtk.util.numpy_support import vtk_to_numpy, numpy_to_vtk
from vtk.util import numpy_support
import scipy.ndimage
from scipy.stats import t as student_t
from collections import namedtuple
from datetime import datetime, timedelta
from pathlib import Path
from xyz2lonlat_layers import run_xyz_layers, run_xyz_layers_serial
from mpi4py import MPI

ModelDate = namedtuple("ModelDate", "year month")
SURFACE_PRESSURE_FIELD = "ZonalSurfacePressure"

################################################################################
class Cell3D():
    def __init__(self, vtp_series):
        global data_names
        self.vtp_series = vtp_series
        self.ugrid = vtk.vtkUnstructuredGrid()  # final result

        # Load DS1
        ds1 = load_dataset_bdry(vtp_series[0], 0, 'P/Ps')

        points1 = ds1.GetPoints()
        self.ugrid.SetPoints(points1)

        self.num_attrs = ds1.GetCellData().GetNumberOfArrays()

        self.attr_list  = [None] * self.num_attrs     # to store attribute arrays
        self.attr_names = [None] * self.num_attrs

        for i in range(self.num_attrs):
            attr1 = ds1.GetCellData().GetArray(i)
            self.attr_names[i] = attr1.GetName()

        data_names = self.attr_names
        
        
    # Progressively constructs 3D wedge cells, from surface interface upwards   
    def construct(self):
        # Bottom interface is ground: P/Ps=1 by definition
        file1 = self.vtp_series[0]
        ds1   = load_dataset_bdry(file1, 0, 'P/Ps')
        
        for i, file2 in enumerate(self.vtp_series[1:]): # loop through layers to (file2 is used to determine upper interface)
            ds2 = load_dataset(file1, file2, 'P/Ps') # upper interface

            # Construct cells between two layers and add them to ugrid
            self.add_cells(ds1, ds2, (i+1))

            ds1   = ds2 # set upper interface as next lower interfaces
            file1 = file2

        # Top interface is P/Ps=0 by definition
        ds2 = load_dataset_bdry(file2, nz, 'P/Ps')
        self.add_cells(ds1, ds2, (i+1))

        # Set attributes for the ugrid
        for i in range(self.num_attrs):
            attr_array = numpy_to_vtk(self.attr_list[i])
            attr_array.SetName(self.attr_names[i])

            self.ugrid.GetCellData().AddArray(attr_array)
            
        delete_files(run+'_tri'+'*'+str(t).zfill(4)+'.vtp')

        return self.ugrid

    # Function to construct cells between two layers (ds1 and ds2) and
    # then add them to the unstructured grid (ugrid)
    # Here, ugrid has already had vtkPoints from ds1
    def add_cells(self, ds1, ds2, cell_layer_id=0):
        # Points and coordinates at all interfaces below current layer
        points         = self.ugrid.GetPoints()
        coords         = vtk_to_numpy(points.GetData())

        # Upper interface
        points2        = ds2.GetPoints()
        num_points2    = ds2.GetNumberOfPoints()
        coords2        = vtk_to_numpy(points2.GetData())
        num_cells2     = ds2.GetNumberOfCells()
        cellformation2 = vtk_to_numpy(ds2.GetPolys().GetData())
            
        # Add points and coordinates for upper interface
        coords = np.concatenate((coords, coords2))
        points.SetData(numpy_to_vtk(coords))
        self.ugrid.SetPoints(points)
        num_points  = points.GetNumberOfPoints()
        
        startID = 0
        # loop through cells in ds2
        for i in range(num_cells2):
            size     = cellformation2[startID]
            pnt_ids  = cellformation2[(startID+1):(startID+1+size)]

            pnt_ids1 = pnt_ids + (num_points - 2*num_points2)
            pnt_ids2 = pnt_ids + (num_points -   num_points2)
            
            # 6 points in wedge cell
            pnt_ids  = np.concatenate((pnt_ids1, pnt_ids2))

            # Triangular cells
            self.ugrid.InsertNextCell(vtk.VTK_WEDGE , len(pnt_ids), pnt_ids)
    
            startID = startID + 1 + size

        # Set the cell attributes from layer between lower and upper interfaces
        for i in range(self.num_attrs):
            attr = ds1.GetCellData().GetArray(i)

            if (self.attr_list[i] is None):
                self.attr_list[i] = attr
            else:
                self.attr_list[i] = np.concatenate((self.attr_list[i], attr))
    
    def construct_3Dimage(self):
        # Construct an unstructured grid
        ugrid = self.construct()

         # Write out 3D unstructured data
        if (len(idxs)==1):
            writer = vtk.vtkUnstructuredGridWriter()
            writer.SetFileTypeToBinary()
            writer.SetFileName(f"{run}_{t:04d}.vtk")
            writer.SetInputData(ugrid)
            writer.Write()

        # Resample ugrid to a regular grid
        img = vtk.vtkResampleToImage()
        img.SetInputDataObject(ugrid)        
        img.SetUseInputBounds(False)
        img.SetSamplingDimensions(lon_dim, lat_dim, vert_dim)
        img.SetSamplingBounds(lon_min, lon_max, lat_min, lat_max, vert_min, vert_max)
        img.Update()
        
        rgrid    = img.GetOutput()
        pnt_data = rgrid.GetPointData()

        shape = (vert_dim, lat_dim, lon_dim)
        valid_array = pnt_data.GetArray("vtkValidPointMask")
        if valid_array is None:
            raise RuntimeError("VTK resampling did not return a valid-point mask.")
        valid = vtk_to_numpy(valid_array).reshape(shape).astype(bool)
        filter_weight = None
        if not valid.all():
            # Normalize the vertical Gaussian by the valid contribution so that
            # VTK's fill values cannot contaminate neighboring valid levels.
            filter_weight = scipy.ndimage.gaussian_filter1d(valid.astype(float), 1, axis=0)

        img1 = vtk.vtkImageData()
        img2 = vtk.vtkImageData()
        img3 = vtk.vtkImageData()

        img1.SetDimensions(1,       lat_dim, vert_dim);
        img2.SetDimensions(lon_dim, 1,       vert_dim);
        img3.SetDimensions(lon_dim, lat_dim, vert_dim);

        img1.SetSpacing(rgrid.GetSpacing())
        img2.SetSpacing(rgrid.GetSpacing())
        img3.SetSpacing(rgrid.GetSpacing())

        img1.SetOrigin(rgrid.GetOrigin())
        img2.SetOrigin(rgrid.GetOrigin()[0], 0, rgrid.GetOrigin()[2])
        img3.SetOrigin(rgrid.GetOrigin())

        vertical_profile = []
        for name in self.attr_names:
            globe = vtk_to_numpy(pnt_data.GetArray(name)).reshape(shape)
            if filter_weight is None:
                globe = scipy.ndimage.gaussian_filter1d(globe, 1, axis=0)
                zonal = longitude_mean(globe)
                merid = latitude_mean(globe)
                profl = latitude_mean(zonal[:, :, None])[:, 0].tolist()
            else:
                globe = filter_valid_samples(globe, valid, filter_weight)
                zonal = longitude_mean(globe, valid)
                merid = latitude_mean(globe, valid)
                profl = sphere_mean(globe, valid).tolist()

            attr1 = numpy_to_vtk(zonal.reshape(Nzonal)); attr1.SetName(name)
            attr2 = numpy_to_vtk(merid.reshape(Nmerid)); attr2.SetName(name)
            attr3 = numpy_to_vtk(globe.reshape(Ngrid));  attr3.SetName(name)

            img1.GetPointData().AddArray(attr1)
            img2.GetPointData().AddArray(attr2)
            img3.GetPointData().AddArray(attr3)
            vertical_profile.append(profl) 
        
        if compressible == 'y':
            diagnostics = zonal_diagnostics(img1.GetPointData(), img3.GetPointData(),
                                            valid if filter_weight is not None else None)
            diagnostics[SURFACE_PRESSURE_FIELD] = zonal_surface_pressure(pnt_data, valid)
            annual_means = zonal_statistics.update(
                diagnostics,
                return_block_means=annual_root is not None)
            if annual_means is not None:
                year, first = export_blocks[zonal_statistics.snapshot_count]
                write_annual_mean(annual_root, Path(run).name, year, first, t, img1,
                                  annual_means, season=season)

        # Write out data
        file_out = f"{run}_{t:04d}"

        # Write image (uniform grid) data
        writer = vtk.vtkXMLImageDataWriter()

        # Write 3D Cartesian grid data
        write_vti(writer, f"{file_out}_{season}.vti", img3)

        # Write zonal projection
        write_vti(writer, f"{file_out}_zonal_{season}.vti", img1)

        # Write meridional projection
        write_vti(writer, f"{file_out}_merid_{season}.vti", img2)

        if compressible=='y':
            if t == idxs[-1]: # write average statistics
                statistics = vtk.vtkImageData()
                statistics.SetDimensions(1, lat_dim, vert_dim);
                statistics.SetSpacing(rgrid.GetSpacing())
                statistics.SetOrigin(rgrid.GetOrigin())

                zonal_statistics.add_to_image(statistics)

                if len(idxs) == 1 and annual_root is None:
                    stats_file = f"{run}_{idxs[0]:04d}_statistics_zonal_{season}.vti"
                else:
                    stats_file = f"{run}_statistics_zonal_{season}.vti"
                    
                write_vti(writer, stats_file, statistics)
                try:
                    from compare_zonal_climates_uncertainty import write_climatology_convergence
                    report = write_climatology_convergence(Path(stats_file), statistics, table_weighting)
                    print(f"Saved convergence table: {report}", flush=True)
                except (ImportError, ValueError) as exc:
                    print(f"Convergence table unavailable: {exc}", file=sys.stderr, flush=True)

                # Save vertical profiles in csv file
                vertical_profile = np.array(vertical_profile).T
                csv_file = f"{file_out}_{season}.csv"
                with open(csv_file, 'w', newline='') as file:
                    writer = csv.writer(file)
                    writer.writerow(data_names)
                    for row in vertical_profile:
                        writer.writerow(row)

                
###############################################################################################################################
# Loads data from a vtk polydata file and sets vertical coordinate of interface based on attr_to_fill
def load_dataset(file1, file2, attr_to_fill=None):
    # Each reader must own a separate output. Reusing a reader for the
    # second file overwrites the first layer's vtkPolyData.
    ugrid1 = load_dataset_bdry(file1, 0)
    ugrid2 = load_dataset_bdry(file2, 0)

    if (attr_to_fill is not None):
        set_vert_coord(ugrid1, ugrid2, attr_to_fill) # interface coordinate is average of coordinates of adjacent layers

    return ugrid2

#########################################################################################################################################
# Sets third coordinate of a vertex on specified interface as  average of data defined by attr_name of all cells that share the vertex.
# Currently, the vertical dimension is the scaled value of the average normalized pressure, P/Ps
def set_vert_coord(ugrid1, ugrid2, attr_name):
    # Load data from layers adjacent to current interface
    coords1        = vtk_to_numpy(ugrid1.GetPoints().GetData())
    num_points1    = coords1.shape[0]
    attrs1         = vtk_to_numpy(ugrid1.GetCellData().GetArray(attr_name)) # data to use as the vertical coordinate (currently P/Ps)
    cellformation1 = vtk_to_numpy(ugrid1.GetPolys().GetData())
    num_cells1     = ugrid1.GetNumberOfCells()
        
    coords2        = vtk_to_numpy(ugrid2.GetPoints().GetData())
    num_points2    = coords2.shape[0]
    attrs2         = vtk_to_numpy(ugrid2.GetCellData().GetArray(attr_name)) 
    cellformation2 = vtk_to_numpy(ugrid2.GetPolys().GetData())
    num_cells2     = ugrid2.GetNumberOfCells()   

    # Loop through in layer below interface
    weights = np.zeros(num_points1) 
    startID = 0
    for i in range(num_cells1):
        size    = cellformation1[startID]
        pnt_ids = cellformation1[(startID+1):(startID+1+size)]
        for pnt in pnt_ids:
            coords1[pnt,2]  = coords1[pnt,2] * weights[pnt] + attrs1[i] * vert_scale # compute average value of data used for vertical coordinate
            weights[pnt]   += 1
            coords1[pnt,2] /= weights[pnt]                                           # increment weighted average
        startID = startID + 1 + size

    # Loop through cells in layer above interfaces
    startID = 0
    weights = np.zeros(num_points2) 
    for i in range(num_cells2):
        size    = cellformation2[startID]
        pnt_ids = cellformation2[(startID+1):(startID+1+size)]
        for pnt in pnt_ids:
            coords2[pnt,2] = coords2[pnt,2] * weights[pnt] + attrs2[i] * vert_scale # compute average value of data used for vertical coordinate
            weights[pnt]   += 1
            coords2[pnt,2] /= weights[pnt]                                          # increment weighted average
        startID = startID + 1 + size

    # Interface vertical coordinate is average of vertical coordinates of adjacent layers
    coords1[:,2] = (coords1[:,2] + coords2[:,2])/2
    
    # Update vertical coordinate for this layer
    ugrid2.GetPoints().SetData(numpy_to_vtk(coords1))


# Loads data from a vtk polydata file and sets vertical coordinate of top and bottom interfaces based on attr_to_fill
def load_dataset_bdry(file, interface, attr_to_fill=None):
    reader = vtk.vtkXMLPolyDataReader()
    reader.SetFileName(file)
    reader.Update()
    ugrid = reader.GetOutput()

    if (attr_to_fill is not None):
        set_vert_coord_bdry(ugrid, interface) # set vertical coordinate to be scaled value of data given by attr_to_fill (P/Ps)

    return ugrid


#########################################################################################################################################
# Sets third coordinate of a vertex for top and bottom interfaces
def set_vert_coord_bdry(ugrid, interface):
    # Get point coordinate array
    coords = vtk_to_numpy(ugrid.GetPoints().GetData())

    if interface == 0:    # ground
        coords[:,2] = 1 
    elif interface == nz: # top of atmosphere
        coords[:,2] = 0 

    # Update vertical coordinate for this layer
    ugrid.GetPoints().SetData(numpy_to_vtk(coords))
    

#########################################################################################################################################
# Functions to convert between images and numpy arrays
def read_vti_images(file_list):
    """
    Reads VTI image files from a list of file names.
    
    Args:
        file_list (list): List of VTI file paths to read.
    
    Returns:
        list: A list of VTK image data objects.
    """
    vti_images = []

    for file_name in file_list:
        reader = vtk.vtkXMLImageDataReader()
        reader.SetFileName(file_name)
        reader.Update()
        vti_images.append(reader.GetOutput())

    return vti_images


def time_mean():
    # Computes time means of meridional and zonal averages and vertical profile
    zonal = avg_images("_zonal") # zonal projection
    avg_images("_merid")         # meridional projection
    avg_images("")               # complete 3D data

    point_data = zonal.GetPointData()
    num_attrs  = point_data.GetNumberOfArrays()

    data_names       = []
    vertical_profile = []
    for i in range(num_attrs):
        data_names.append(point_data.GetArrayName(i))
        array = vtk_to_numpy(point_data.GetArray(i))
        array = array.reshape((vert_dim, lat_dim))
        profile = latitude_mean(array[:, :, None], np.isfinite(array[:, :, None]))[:, 0].tolist()
        vertical_profile.append(profile)

    vertical_profile = np.array(vertical_profile).T
    
    with open(run+"_"+season+".csv", 'w', newline='') as file:
        writer = csv.writer(file)
        writer.writerow(data_names)
        for row in vertical_profile:
            writer.writerow(row)
   
    # Multi-snapshot runs reach here only after all final VTI and CSV outputs
    # have been written. Remove only the snapshot paths used by this run/season.
    removed = 0
    for file_type in ("", "_zonal", "_merid"):
        for path in snapshot_vti_paths(file_type):
            try:
                path.unlink()
            except FileNotFoundError:
                continue
            removed += 1
    print(f"Removed {removed} intermediate snapshot VTI files.", flush=True)

    for i in idxs:
        tag = f"_{i:04d}"
        delete_files(f"{run}{tag}_{season}.vtk")
        delete_files(f"{run}{tag}_{season}.csv")


def snapshot_vti_paths(file_type):
    return [Path(f"{run}_{index:04d}{file_type}_{season}.vti") for index in idxs]


def write_vti(writer, filename, image):
    writer.SetFileName(str(filename))
    writer.SetInputData(image)
    if writer.Write() != 1 or writer.GetErrorCode() != 0:
        raise OSError(f"Could not write VTI file: {filename}")


def avg_images(file_type):
    # Average all image files specified by file_type.
    vti_files = snapshot_vti_paths(file_type)

    # ---- Read the first file to get array names and metadata ----
    reader = vtk.vtkXMLImageDataReader()
    reader.SetFileName(str(vti_files[0]))
    reader.Update()
    image       = reader.GetOutput()
    point_data  = image.GetPointData()
    n_arrays    = point_data.GetNumberOfArrays()
    array_names = [point_data.GetArrayName(i) for i in range(n_arrays)]
    npts        = image.GetNumberOfPoints()

    # ---- Initialize dictionary to hold sums for each array ----
    sum_dtype = np.float64 if file_type == "_zonal" else np.float32
    sums = {
        name: np.zeros(npts, dtype=sum_dtype)
        for name in array_names
    }
    nfiles = 0

    # ---- Loop through all files and accumulate data ----
    for filename in vti_files:
        reader.SetFileName(str(filename))
        reader.Update()
        image      = reader.GetOutput()
        if reader.GetErrorCode() != 0 or image.GetNumberOfPoints() != npts or npts == 0:
            raise OSError(f"Could not read snapshot VTI file: {filename}")
        point_data = image.GetPointData()
       
        for name in array_names:
            array_vtk   = point_data.GetArray(name)
            array_np    = numpy_support.vtk_to_numpy(array_vtk)
            sums[name] += array_np
           
        nfiles += 1

    # ---- Average and convert back to VTK arrays ----
    output_image = vtk.vtkImageData()
    output_image.DeepCopy(image)  # copy geometry and topology

    for name in array_names:
        avg_np = sums[name] / nfiles
        avg_vtk = numpy_support.numpy_to_vtk(avg_np, deep=True)
        avg_vtk.SetName(name)
        output_image.GetPointData().AddArray(avg_vtk)

    # ---- Write the averaged image ----
    writer = vtk.vtkXMLImageDataWriter()
    write_vti(writer, f"{run}{file_type}_{season}.vti", output_image)

    return output_image
    
def divide_by_coverage(total, coverage):
    """Return NaN at grid points without any valid contributors."""
    result = np.full(np.shape(total), np.nan, dtype=np.float64)
    np.divide(total, coverage, out=result, where=coverage > 0)
    return result


def filter_valid_samples(values, valid, filter_weight):
    numerator = scipy.ndimage.gaussian_filter1d(
        np.where(valid, values, 0), 1, axis=0, output=np.float64)
    # Preserve holes instead of reporting interpolated values outside the mesh.
    filtered = np.full(values.shape, np.nan, dtype=np.float64)
    np.divide(numerator, filter_weight, out=filtered, where=valid)
    return filtered


def longitude_mean(values, valid=None):
    # The uniform VTI grid includes both periodic endpoints. Give each half weight.
    if valid is None:
        interior_sum = np.sum(values[..., 1:-1], axis=-1, dtype=np.float64)
        endpoints = 0.5 * values[..., 0] + 0.5 * values[..., -1]
        return (interior_sum + endpoints) / (values.shape[-1] - 1)

    interior_sum = np.sum(values[..., 1:-1], axis=-1, dtype=np.float64,
                          where=valid[..., 1:-1])
    endpoints = (0.5 * np.where(valid[..., 0], values[..., 0], 0)
                 + 0.5 * np.where(valid[..., -1], values[..., -1], 0))
    coverage = (np.count_nonzero(valid[..., 1:-1], axis=-1)
                + 0.5 * valid[..., 0] + 0.5 * valid[..., -1])
    return divide_by_coverage(interior_sum + endpoints, coverage)


def latitude_weights(nlat):
    """Area of the band of each latitude row (rows from pole to pole, both poles included), sum 1."""
    edges = np.deg2rad(np.linspace(-90, 90, nlat))
    edges = np.concatenate(([-np.pi/2], 0.5*(edges[1:] + edges[:-1]), [np.pi/2]))
    return 0.5*np.diff(np.sin(edges))


def latitude_mean(values, valid=None):
    """Mean over latitude of values(level, latitude, longitude), each row weighted by its area on the sphere."""
    weight = latitude_weights(values.shape[1])[None, :, None]
    if valid is None:
        return np.sum(values*weight, axis=1, dtype=np.float64)
    weight = np.broadcast_to(weight, values.shape)
    return divide_by_coverage(np.sum(values*weight, axis=1, dtype=np.float64, where=valid),
                              np.sum(weight, axis=1, where=valid))


def sphere_mean(values, valid):
    """Mean over the sphere of values(level, latitude, longitude) at the valid points, weighted by area."""
    weight = np.broadcast_to(latitude_weights(values.shape[1])[None, :, None], values.shape).copy()
    weight[..., [0, -1]] *= 0.5 # the first and the last longitude are the same meridian
    return divide_by_coverage(np.sum(values*weight, axis=(1, 2), dtype=np.float64, where=valid),
                              np.sum(weight, axis=(1, 2), where=valid))


def zonal_surface_pressure(point_data, valid):
    """Sample the column's Ps before vertical smoothing and average in longitude."""
    pressure = point_data.GetArray("Ps")
    if pressure is None:
        return np.full(valid.shape[1], np.nan)
    values = vtk_to_numpy(pressure).reshape(valid.shape)
    column = np.full(valid.shape[1:], np.nan)
    # Ps is a column quantity. Use the lowest valid sample at each longitude.
    for field, mask in zip(values[::-1], valid[::-1]):
        use = np.isnan(column) & mask & np.isfinite(field) & (field > 0)
        column[use] = field[use]
    return longitude_mean(column, np.isfinite(column))


def zonal_diagnostics(zonal_data, globe_data, valid=None):
    shape = (vert_dim, lat_dim, lon_dim)
    zonal_shape = (vert_dim, lat_dim)

    temperature = vtk_to_numpy(zonal_data.GetArray("Temperature")).reshape(zonal_shape)
    u = vtk_to_numpy(zonal_data.GetArray("Velocity_Zonal")).reshape(zonal_shape)
    v = vtk_to_numpy(zonal_data.GetArray("Velocity_Meridional")).reshape(zonal_shape)

    # Departures from the instantaneous zonal mean give the total zonal eddies
    # (stationary plus transient) after averaging their products over time.
    t_globe = vtk_to_numpy(globe_data.GetArray("Temperature")).reshape(shape)
    u_globe = vtk_to_numpy(globe_data.GetArray("Velocity_Zonal")).reshape(shape)
    v_globe = vtk_to_numpy(globe_data.GetArray("Velocity_Meridional")).reshape(shape)

    # First-order diagnostics are the longitude means of T and u.
    diagnostics = {
        "Temperature": temperature,
        "Velocity_Zonal": u,
        "TemperatureVariance": np.empty(zonal_shape),
        "EddyHeatFlux": np.empty(zonal_shape),
        "EddyMomentumFlux": np.empty(zonal_shape),
        "EddyKineticEnergy": np.empty(zonal_shape),
    }
    for k in range(vert_dim):
        valid_level = valid[k] if valid is not None else None
        t_eddy = t_globe[k] - temperature[k, :, None]
        u_eddy = u_globe[k] - u[k, :, None]
        v_eddy = v_globe[k] - v[k, :, None]
        # The longitude means of T'², v'T', u'v', and (u'²+v'²)/2
        # measure temperature variance, eddy heat flux, eddy momentum flux,
        # and horizontal eddy kinetic energy, respectively.
        diagnostics["TemperatureVariance"][k] = longitude_mean(t_eddy * t_eddy, valid_level)
        diagnostics["EddyHeatFlux"][k] = longitude_mean(v_eddy * t_eddy, valid_level)
        diagnostics["EddyMomentumFlux"][k] = longitude_mean(u_eddy * v_eddy, valid_level)
        diagnostics["EddyKineticEnergy"][k] = 0.5 * (
            longitude_mean(u_eddy * u_eddy, valid_level) + longitude_mean(v_eddy * v_eddy, valid_level))
    return diagnostics


def season_year(date):
    # Label December by the year containing the following January and February.
    return date.year + (date.month == 12)


def model_date(start, days):
    """(year, month) of the day `days` after start, in the model's calendar: every year has 365 days (src/calendar.f90)."""
    first = (datetime(2001, start.month, min(start.day, 28) if start.month == 2 else start.day) - datetime(2001, 1, 1)).days
    year, day = divmod(first + days, 365)
    return ModelDate(start.year + year, (datetime(2001, 1, 1) + timedelta(days=day)).month)


def complete_season_blocks(indices, start_date, step_days, months):
    """Return (season year, indices) for seasons fully covered by the window."""
    def date_at(index):
        return model_date(start_date, index * step_days)

    for year, group in groupby(indices, key=lambda i: season_year(date_at(i))):
        block = list(group)
        neighbors = (date_at(block[0] - 1), date_at(block[-1] + 1))
        if not any(d.month in months and season_year(d) == year for d in neighbors):
            yield year, block


def ci_block_sizes(indices, seasonal, start_date, step_days, block_length):
    """Return the number of snapshots in each consecutive confidence-interval block."""
    if seasonal:
        group_sizes = [sum(1 for _ in group)
                       for _, group in groupby(indices, key=lambda i: season_year(
                           model_date(start_date, i * step_days)))]
    else:
        group_sizes = [1] * len(indices)

    sizes = [sum(group_sizes[i:i + block_length])
             for i in range(0, len(group_sizes), block_length)]
    if len(sizes) > 1 and len(group_sizes) % block_length:
        # Include all snapshots without making an undersized final block.
        last_size = sizes.pop()
        sizes[-1] += last_size
    return sizes


class ZonalStatistics:
    """Accumulate snapshot and block statistics on the latitude–P/Ps grid."""

    def __init__(self, block_sizes, *, export_ends=()):
        self.block_sizes = block_sizes
        self.snapshot_count = 0
        self.block_count = 0
        self.block_sample_count = 0
        self.time_mean = {}
        self.time_m2 = {}
        self.block_sum = {}
        self.block_mean = {}
        self.block_m2 = {}
        self.export_ends = set(export_ends)
        self.export_sum = {} if self.export_ends and self.export_ends != set(np.cumsum(block_sizes)) else None
        self.export_sample_count = 0

    def update(self, diagnostics, *, return_block_means=False):
        self.snapshot_count += 1

        # One value per saved time and grid point. Welford updates give the
        # climatological mean and snapshot variance with equal snapshot weights.
        for name, values in diagnostics.items():
            if self.snapshot_count == 1:
                self.time_mean[name] = values.copy()
                self.time_m2[name] = np.zeros_like(values)
                self.block_sum[name] = np.zeros_like(values)
                self.block_mean[name] = np.zeros_like(values)
                self.block_m2[name] = np.zeros_like(values)
            delta = values - self.time_mean[name]
            self.time_mean[name] += delta / self.snapshot_count
            self.time_m2[name] += delta * (values - self.time_mean[name])
            self.block_sum[name] += values
            if self.export_sum is not None:
                if self.snapshot_count == 1:
                    self.export_sum[name] = np.zeros_like(values)
                self.export_sum[name] += values

        completed = None
        block_size = self.block_sizes[self.block_count]
        if self.snapshot_count == self.block_sample_count + block_size:
            self.block_count += 1
            self.block_sample_count += block_size
            if return_block_means and self.export_sum is None:
                completed = {}
            for name, total in self.block_sum.items():
                mean = total / block_size
                if completed is not None:
                    completed[name] = mean
                delta = mean - self.block_mean[name]
                self.block_mean[name] += (block_size / self.block_sample_count) * delta
                self.block_m2[name] += block_size * delta * (mean - self.block_mean[name])
                total.fill(0)
        if self.export_sum is not None and self.snapshot_count in self.export_ends:
            count = self.snapshot_count - self.export_sample_count
            completed = {name: total / count for name, total in self.export_sum.items()}
            self.export_sample_count = self.snapshot_count
            for total in self.export_sum.values():
                total.fill(0)
        return completed

    def add_to_image(self, image):
        # TimeStdDev measures variability across snapshots. CI95HalfWidth
        # estimates sampling uncertainty of the climatological mean at each point.
        # For B independent, sufficiently long blocks of sizes n_b, use
        # SE^2 = sum_b n_b*(block_mean_b - time_mean)^2 / ((B-1)*sum_b n_b).
        # This weights unequal blocks assuming their variances scale as 1/n_b.
        # For equal blocks it reduces to the sample variance of block means / B.
        if self.block_count > 1:
            critical_value = student_t.ppf(0.975, df=self.block_count - 1)

        for name, mean in self.time_mean.items():
            if name == SURFACE_PRESSURE_FIELD:
                add_mean_field(mean, name, image)
                continue
            time_std = np.full_like(mean, np.nan)
            half_width = np.full_like(mean, np.nan)
            if self.snapshot_count > 1:
                time_std = np.sqrt(self.time_m2[name] / (self.snapshot_count - 1))
            if self.block_count > 1:
                variance = self.block_m2[name] / ((self.block_count - 1) * self.snapshot_count)
                half_width = critical_value * np.sqrt(variance)
            add_scalar_data(mean, mean.size, name, image)
            add_scalar_data(time_std, mean.size, f"{name}_TimeStdDev", image)
            add_scalar_data(half_width, mean.size, f"{name}_CI95HalfWidth", image)

        # Record actual snapshot counts in each block in VTI Field Data.
        sizes = numpy_to_vtk(np.array(self.block_sizes, dtype=np.int64), deep=True)
        sizes.SetName("CIBlockSizes")
        image.GetFieldData().AddArray(sizes)
        count = numpy_to_vtk(np.array([self.block_count], dtype=np.int64), deep=True)
        count.SetName("CIBlockCount")
        image.GetFieldData().AddArray(count)


def write_annual_mean(root, run_name, year, first_index, last_index, grid, means, *, season="all"):
    """Save one year or one season on the same zonal grid as the pooled output."""
    output = root / run_name / f"year_{year:02d}" / f"{run_name}_statistics_zonal_{season}.vti"
    output.parent.mkdir(parents=True, exist_ok=True)
    image = vtk.vtkImageData()
    image.CopyStructure(grid)
    for name, mean in means.items():
        add_mean_field(mean, name, image)
    metadata = {
        "CIBlockSizes": [last_index - first_index + 1],
        "CIBlockCount": [1],
        "SnapshotIndexRange": [first_index, last_index],
    }
    for name, values in metadata.items():
        array = numpy_to_vtk(np.asarray(values, dtype=np.int64), deep=True)
        array.SetName(name)
        image.GetFieldData().AddArray(array)
    # Publish a complete file if interrupted while writing.
    temporary = output.with_name(f".{output.name}.{os.getpid()}.vti")
    try:
        write_vti(vtk.vtkXMLImageDataWriter(), temporary, image)
        temporary.replace(output)
    finally:
        temporary.unlink(missing_ok=True)
    print(f"Saved {season} mean for model year {year} (indices {first_index}–{last_index}): {output}",
          flush=True)


def write_zonal_archive(output, pooled, annual_dir):
    """Package the pooled zonal statistic and annual block means for diagnosis."""
    output.parent.mkdir(parents=True, exist_ok=True)
    run_name = annual_dir.name
    with NamedTemporaryFile(dir=output.parent, prefix=f".{output.name}.", delete=False) as handle:
        temporary = Path(handle.name)
    try:
        with tarfile.open(temporary, "w:gz", compresslevel=1) as archive:
            archive.add(pooled, arcname=f"{run_name}/pooled/{pooled.name}")
            for annual in sorted(annual_dir.glob(f"year_*/{pooled.name}")):
                archive.add(annual, arcname=f"{run_name}/{annual.parent.name}/{annual.name}")
        temporary.replace(output)
    finally:
        temporary.unlink(missing_ok=True)
    print(f"Saved pooled and annual zonal statistics in {output}", flush=True)


def add_scalar_data(data, N, name, img):
    # Adds scalar data of total size N to vtk img with given name
    
    attr = numpy_to_vtk(data.reshape(N), deep=True)
    attr.SetName(name)
    
    img.GetPointData().AddArray(attr)


def add_mean_field(mean, name, image):
    if name == SURFACE_PRESSURE_FIELD:
        array = numpy_to_vtk(mean, deep=True)
        array.SetName(name)
        image.GetFieldData().AddArray(array)
    else:
        add_scalar_data(mean, mean.size, name, image)

class _Fmt(argparse.ArgumentDefaultsHelpFormatter,
           argparse.RawDescriptionHelpFormatter):
    pass

DOC = textwrap.dedent("""\
  Example 1:
    python lonlat_to_3D.py SimpleJ5J7Z30 y 5 7 30 n 1 365
      processes compressible data from run SimpleJ5J7Z30 with levels 5 to 7 and 30 layers
      for *.vtk.tgz data files with indices 1 to 365

  Example 2 (seasonal statistics):
    python lonlat_to_3D.py SimpleJ5J7Z30 y 5 7 30 y spring 1 365 --step-days 5
      processes compressible data from run SimpleJ5J7Z30 with levels 5 to 7 and 30 layers for spring
      for *.vtk.tgz data with indices 1 to 365 saved every 5 days

  Example 3 (seasonal statistics starting from June 21):
    python lonlat_to_3D.py SimpleJ5J7Z30 y 5 7 30 y spring 1 365 --step-days 5 --start-date 0001-06-21
      processes compressible data from run SimpleJ5J7Z30 with levels 5 to 7 and 30 layers for spring
      for *.vtk.tgz data with indices 1 to 365 saved every 5 days with first data from June 21.

  If t2 ≠ t1, the following time-averaged data are saved (suffix _season if seasons == 'y'):
    run.vti             3D uniform (lon,lat,P/Ps) 3D image data
    run_zonal.vti       2D uniform (lat,P/Ps)     zonally averaged image data
    run_merid.vti       2D uniform (lon,P/Ps)     meridionally averaged image data
    run_zonal.vti       2D uniform (lat,P/Ps)     zonally averaged image data averaged over times [t1,t2]
    run_merid.vti       2D uniform (lon,P/Ps)     meridionally averaged image data averaged over times [t1,t2]
    run_statistics_zonal.vti  2D uniform (lat,P/Ps)  climatological means, temporal standard deviations, and CI half-widths
    run.csv             1D (P/Ps)                 vertical profiles averaged over the sphere

  If t2 == t1 (single time), the following are saved:
    run_tttt.vtk             3D unstructured (lon,lat,P/Ps) 3D vtk on adaptive grid
    run_tttt.vti             3D uniform      (lon,lat,P/Ps) 3D image data
    run_tttt_zonal.vti       2D uniform      (lat,P/Ps)     zonally averaged image data
    run_tttt_merid.vti       2D uniform      (lon,P/Ps)     meridionally averaged image data
    run_tttt_zonal.vti       2D uniform      (lat,P/Ps)     zonally averaged image data averaged over times [t1,t2]
    run_tttt_merid.vti       2D uniform      (lon,P/Ps)     meridionally averaged image data averaged over times [t1,t2]
    run_tttt_statistics_zonal.vti  2D uniform (lat,P/Ps)  eddy statistics for the single snapshot
    run_tttt.csv             1D              (P/Ps)         vertical profiles averaged over the sphere

  For compressible data, the statistics VTI includes climatological means and
  _TimeStdDev and _CI95HalfWidth arrays for temperature, zonal velocity, temperature variance,
  eddy heat and momentum fluxes, and eddy kinetic energy. Eddy products use
  departures from the instantaneous zonal mean (Peixoto and Oort, 1992,
  Physics of Climate, pp. 62–63). Each selected snapshot has equal weight.
  _TimeStdDev is the sample standard deviation over snapshots (divisor n-1)
  and is NaN for a single snapshot. _CI95HalfWidth is the pointwise 95%
  confidence half-width of the mean, estimated from temporal block means
  (NaN with fewer than two blocks). Check that the estimate is stable as
  block length increases. CIBlockCount and CIBlockSizes are VTI Field Data.

  3D data has dimensions N x N/2 x nz. The vertical coordinate is P/Ps.
""")

DEFAULT_START_DATE_STR = "0001-03-22"

def parse_start_date(s: str) -> datetime:
    """
    Accepts:
      - YYYY-MM-DD (ISO), e.g., 2025-03-22
      - M-D (year defaults to 0001), e.g., 3-22 or 03-22
      - M/D likewise, e.g., 3/22
    Returns a datetime at 00:00:00.
    """
    if not s:
        return datetime(1, 3, 22)
    # try ISO first
    try:
        return datetime.fromisoformat(s)
    except ValueError:
        pass
    # allow M-D or M/D with default year=0001
    s2 = s.replace("/", "-")
    try:
        m, d = map(int, s2.split("-"))
        return datetime(1, m, d)
    except Exception:
        raise argparse.ArgumentTypeError("Use YYYY-MM-DD or M-D (year defaults to 0001).")

def parse_args():
    p = argparse.ArgumentParser(
        prog="lonlat_to_3D.py",
        description=
        """
Generates a 3D data files, zonal/meridional projections and vertical profiles
from a series of layers in directory folder.
        
        """,
        epilog=DOC,
        formatter_class=_Fmt,
    )
    
    # required positionals
    p.add_argument("run")
    p.add_argument("compressible", choices=["y","n","Y","N"])
    p.add_argument("Jmin", type=int)
    p.add_argument("Jmax", type=int)
    p.add_argument("nz",   type=int)

    # seasons flag (y/n), then conditionally the season name
    p.add_argument("seasons", choices=["y","n","Y","N"],
                   help="y => seasonal mode (needs season + step-days); n => all")
    p.add_argument("season", nargs="?", default="all",
                   help="season name (required if seasons=='y')")
    # common time bounds
    p.add_argument("t1", type=int)
    p.add_argument("t2", type=int)

    p.add_argument("--output-grid-level", type=int, metavar="J",
                   help="horizontal resolution level of the uniform output grid (default: Jmax)")

    # only used in seasonal mode; optional flag is more robust than a positional
    p.add_argument("--step-days", type=int, default=5,
                   help="days between two saved snapshots; default 5")

    p.add_argument("--ci-block-length", type=int,
                   help="season occurrences per block in seasonal mode (default 1), "
                        "or saved snapshots per block otherwise (default one year)")
    annual_output = p.add_mutually_exclusive_group()
    annual_output.add_argument("--annual-means-dir", "--annual-root", dest="annual_root", type=Path,
                               help="write zonal mean VTIs under DIR/RUN/year_NN for complete years or seasons")
    annual_output.add_argument("--archive", type=Path,
                               help="set the archive path (default: RUN_statistics_zonal_SEASON.tar.gz for complete years or seasons)")
    p.add_argument("--first-model-year", type=int,
                   help="override the first block's model year (default from the first index or season date)")
    p.add_argument("--weighting", choices=("mass", "sigma"), default="mass",
                   help="spatial weighting for the convergence table (default: mass)")
    p.add_argument(
        "--start-date",
        type=parse_start_date,
        default=parse_start_date(DEFAULT_START_DATE_STR),
        help="reference start date. Formats: YYYY-MM-DD or M-D (year defaults to 0001).",
    )
    
    if len(sys.argv) == 1:  # no args → show full help + examples
        print()
        p.print_help(); sys.exit(0)

    a = p.parse_args()
    if a.output_grid_level is None:
        a.output_grid_level = a.Jmax
    elif a.output_grid_level < 0:
        p.error("--output-grid-level must be non-negative.")
    if a.ci_block_length is not None and a.ci_block_length < 1:
        p.error("--ci-block-length must be positive.")
    
    seasons = a.seasons.lower() == "y"
    if seasons and (a.season == "all"):
        p.error("seasonal mode requires a season name (e.g., 'spring').")

    if rank==0:
        for k, v in sorted(vars(a).items()):
            print(f"{k:>12}: {v}", flush=True)

    if a.archive is not None and not a.archive.name.endswith(".tar.gz"):
        p.error("--archive must end in .tar.gz.")
    snapshot_count = a.t2 - a.t1 + 1
    if a.step_days < 1:
        p.error("--step-days must be positive.")
    per_year = max(1, 365 // a.step_days) # snapshots in a model year
    whole_years = 365 % a.step_days == 0  # else no block of snapshots is a year
    complete_years = (not seasons and a.compressible.lower() == "y" and snapshot_count > 0
                      and whole_years and snapshot_count % per_year == 0)
    seasonal_export = seasons and a.compressible.lower() == "y"
    explicit_export = a.annual_root is not None or a.archive is not None
    if explicit_export and not (complete_years or seasonal_export):
        p.error("Block output requires compressible mode and either full years of 365 days or seasonal mode.")
    if complete_years and a.annual_root is None and a.archive is None:
        a.archive = Path(f"{a.run}_statistics_zonal_all.tar.gz")
    if a.first_model_year is None and not seasons:
        a.first_model_year = max(1, (a.t1 - 1) // per_year + 1)
    elif (complete_years or seasonal_export) and a.first_model_year is not None and a.first_model_year < 1:
        p.error("--first-model-year must be positive.")

    # unpack to variable names
    run          = a.run
    compressible = a.compressible.lower()
    Jmin         = a.Jmin
    Jmax         = a.Jmax
    nz           = a.nz
    t1           = a.t1
    t2           = a.t2
    season       = a.season if seasons else "all"
    step_days    = a.step_days
    start_date   = a.start_date 

    block_length = a.ci_block_length if a.ci_block_length is not None else (1 if seasons else per_year)
    return (run, compressible, Jmin, Jmax, nz, seasons, season, t1, t2, step_days,
            start_date, block_length, a.annual_root, a.first_model_year, a.archive, a.weighting,
            a.output_grid_level)

    
#########################################################################################################################################
#    Main program
#########################################################################################################################################
comm = MPI.COMM_WORLD
rank = comm.Get_rank()

# Input parameters
(run, compressible, Jmin, Jmax, nz, seasons, season, t1, t2, step_days,
 start_date, block_length, annual_root, first_model_year, archive_path, table_weighting,
 output_grid_level) = parse_args()

# Set the uniform output grid independently of the input mesh levels Jmin and Jmax.
lat_dim  = int(np.sqrt((10*4**output_grid_level + 2)/2))
lon_dim  = 2*lat_dim
vert_dim = nz

dtheta_min = 180/lat_dim
dtheta_max = dtheta_min * 2**(Jmax - Jmin)

lon_min  = -180 
lon_max  =  180 
lat_min  =  -90 
lat_max  =   90 
vert_min =    0 
vert_max =    1

Ngrid    = lat_dim * lon_dim * vert_dim                                 
Nmerid   = lon_dim * vert_dim
Nzonal   = lat_dim * vert_dim

vert_scale  = 1    # rescaling for P/Ps vertical coordinate

vert_min = vert_scale * vert_min
vert_max = vert_scale * vert_max

# Remove .DS_store to avoid load error
with suppress(OSError):
    os.remove(sys.argv[1]+'/.DS_Store')

if rank == 0:
    print(f"\nInterpolating to uniform {lon_dim} x {lat_dim} x {vert_dim} grid\n", flush=True)
    print(f"Season = {season}\n", flush=True)

if seasons:
    def ceil_div(a, b):
        return -(-a // b)

    # Start dates only; end is the next season's start 
    SEASON_START = {
        'spring': (3, 1),   # Mar 1
        'summer': (6, 1),   # Jun 1
        'fall':   (9, 1),   # Sep 1
        'winter': (12, 1),  # Dec 1
    }
    
    SEASON_ORDER = ['spring', 'summer', 'fall', 'winter']
    
    SEASON_MONTHS = {
        'spring': {3, 4, 5},
        'summer': {6, 7, 8},
        'fall':   {9, 10, 11},
        'winter': {12, 1, 2},
    }

    if season not in SEASON_MONTHS:
        raise ValueError("season must be one of: spring, summer, fall, winter")

    allowed = SEASON_MONTHS[season]
    idxs = []
    for t in range(t1, t2 + 1):  
        dt = model_date(start_date, t * step_days)
        if dt.month in allowed:
            idxs.append(t)
else:
    idxs = range (t1, t2 + 1)
    
idxs = sorted(set(idxs)) # remove duplicates and sort
export_blocks = {}
if seasons and compressible == "y":
    complete = list(complete_season_blocks(idxs, start_date, step_days, allowed))
    if annual_root is None and archive_path is None:
        if complete:
            archive_path = Path(f"{run}_statistics_zonal_{season}.tar.gz")
        elif rank == 0:
            print(f"No complete {season} seasons in the requested range. No archive will be written.",
                  flush=True)

if annual_root is not None or archive_path is not None:
    if seasons:
        if not complete:
            raise ValueError(f"No complete {season} seasons in the requested snapshot range.")
        years, blocks = zip(*complete)
        if first_model_year is not None:
            years = range(first_model_year, first_model_year + len(blocks))
        retained = [index for block in blocks for index in block]
        if rank == 0 and len(retained) != len(idxs):
            print(f"Excluded {len(idxs) - len(retained)} snapshots from partial {season} seasons.", flush=True)
        idxs = retained
    else:
        blocks = [idxs[i:i + 365 // step_days] for i in range(0, len(idxs), 365 // step_days)]
        years = range(first_model_year, first_model_year + len(blocks))
    end = 0
    for year, block in zip(years, blocks):
        end += len(block)
        export_blocks[end] = year, block[0]

if rank == 0 and archive_path is not None:
    annual_staging = TemporaryDirectory(prefix="wavetrisk-annual-")
    annual_root = Path(annual_staging.name)

if rank == 0:
     print(f"{len(idxs)} file indices to process: {list(idxs)}\n", flush=True)

if rank == 0 and compressible == 'y':
    block_sizes = ci_block_sizes(idxs, seasons, start_date, step_days, block_length)
    zonal_statistics = ZonalStatistics(block_sizes, export_ends=export_blocks)
    print(f"95% confidence intervals: {len(block_sizes)} blocks; "
          f"snapshots per block: {block_sizes}", flush=True)

for t in idxs:
    if rank == 0:
        print(f"    Processing file with index {t}", flush=True)
        
    failures = run_xyz_layers(run, Jmin, Jmax, nz, t, t, True)
    if failures:
        # Known on rank 0: a mean without these layers would be wrong. Abort: the other ranks wait in the barrier below
        print(f"Export {t}: layers not converted (export, layer, status): {failures}", flush=True)
        comm.Abort(1)

    comm.Barrier()          # ensure all .vtp files are finished

    if rank != 0:
        continue            # only rank 0 continues past here
   
    vtp_series = []
    for z in range (1, nz+1):
        vtp_series.append(run+'_tri_lonlat_'+str(z).zfill(3)+'_'+str(t).zfill(4)+".vtp")
            
    cell3d = Cell3D(vtp_series)
    cell3d.construct_3Dimage()

# Compute mean over all times
if rank == 0:
    if len(idxs) > 1:
        time_mean()
    if archive_path is not None:
        write_zonal_archive(archive_path, Path(f"{run}_statistics_zonal_{season}.vti"),
                            annual_root / Path(run).name)
        annual_staging.cleanup()

#########################################################################################################################################
