# Average all .vtk, .vti, or .vtp files in current directory, or all WaveTRISK exports in it.
# Automatically averages both point-data and cell-data arrays.
#
# Assumptions:
#   - directory contains only one of: .vtk, .vti, .vtp, WaveTRISK exports
#   - all files have identical geometry/topology
#   - all files have identical point-data and cell-data arrays
#   - array shapes/components match across files
#
# WaveTRISK exports (<run>_<tttt>_tri.vtp or <run>_<tttt>_hex.vtu, one file per export with every layer, read with
# wt_vtk.py):
#   average_vti_vtp_vtk_data.py              averages every layer's arrays -> average.vtp (or average.vtu)
#   average_vti_vtp_vtk_data.py --layer K    averages layer K under the plain array names (Temperature, ...) ->
#                                            average.vtk, as averaging the per-layer files <run>_tri_<kkk>_<tttt>.vtk
# --layer K also reads old exports (<run>_tri_<tttt>.vtk.tgz archives).

import argparse
import glob
import os
import sys
import numpy as np
import vtk
from vtk.util import numpy_support

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))   # wt_vtk.py, also when this script is linked
from wt_vtk import open_export, parse_export, same_grid

ap = argparse.ArgumentParser(description="Average the .vtk, .vti or .vtp files, or the WaveTRISK exports, of the "
                                         "current directory.")
ap.add_argument("--layer", type=int, help="WaveTRISK exports: average layer K only, written as average.vtk")
args = ap.parse_args()


# ------------------------------------------------------------
# Detect file type
# ------------------------------------------------------------

export_files = sorted(f for f in glob.glob("*.vtp") + glob.glob("*.vtu") + glob.glob("*.vtk.tgz") if parse_export(f))
new_exports = [f for f in export_files if not f.endswith(".vtk.tgz")]

vtk_files = sorted(glob.glob("*.vtk"))
vti_files = sorted(glob.glob("*.vti"))
vtp_files = sorted(f for f in glob.glob("*.vtp") if f not in export_files)

if args.layer is not None:
    if not export_files:
        raise FileNotFoundError("--layer: no WaveTRISK export (<run>_<tttt>_tri.vtp, _hex.vtu or .vtk.tgz) found.")
    if len({parse_export(f)[2] for f in export_files}) > 1:
        raise RuntimeError("Found exports of both grids (tri and hex). Keep only one.")
    vtk_files, vti_files, vtp_files = [], [], []
elif new_exports:
    if vtk_files or vti_files or vtp_files or len({parse_export(f)[2] for f in new_exports}) > 1:
        raise RuntimeError("Found WaveTRISK exports and other files (or exports of both grids). Keep only one type.")

types_present = sum(bool(x) for x in (vtk_files, vti_files, vtp_files))

if types_present > 1:
    raise RuntimeError("Found more than one file type among .vtk, .vti, .vtp. Keep only one type.")

if args.layer is not None:
    files = export_files
    Writer = vtk.vtkDataSetWriter
    output_name = "average.vtk"
    filetype = "layer"

elif new_exports:
    files = new_exports
    hex_grid = files[0].endswith(".vtu")
    Writer = vtk.vtkXMLUnstructuredGridWriter if hex_grid else vtk.vtkXMLPolyDataWriter
    output_name = "average.vtu" if hex_grid else "average.vtp"
    filetype = "export"

elif vti_files:
    files = vti_files
    Reader = vtk.vtkXMLImageDataReader
    Writer = vtk.vtkXMLImageDataWriter
    output_name = "average.vti"
    filetype = "vti"

elif vtp_files:
    files = vtp_files
    Reader = vtk.vtkXMLPolyDataReader
    Writer = vtk.vtkXMLPolyDataWriter
    output_name = "average.vtp"
    filetype = "vtp"

elif vtk_files:
    files = vtk_files
    Reader = vtk.vtkDataSetReader
    Writer = vtk.vtkDataSetWriter
    output_name = "average.vtk"
    filetype = "vtk"

else:
    raise FileNotFoundError("No .vtk, .vti, or .vtp files found.")


def read_dataset(filename):
    if filetype == "layer":
        return open_export(filename).layer(args.layer)
    if filetype == "export":
        return open_export(filename).all_layers()

    reader = Reader()
    reader.SetFileName(filename)

    # Important for legacy .vtk files: read all arrays, not only active/default ones.
    if filetype == "vtk":
        reader.ReadAllScalarsOn()
        reader.ReadAllVectorsOn()
        reader.ReadAllTensorsOn()
        reader.ReadAllNormalsOn()
        reader.ReadAllColorScalarsOn()
        reader.ReadAllFieldsOn()

    reader.Update()
    return reader.GetOutput()


def dataset_signature(data):
    if filetype == "vti":
        return (
            data.GetClassName(),
            tuple(data.GetExtent()),
            tuple(data.GetOrigin()),
            tuple(data.GetSpacing()),
            data.GetNumberOfPoints(),
            data.GetNumberOfCells(),
        )

    return (
        data.GetClassName(),
        data.GetNumberOfPoints(),
        data.GetNumberOfCells(),
    )


def get_array_names(data_attributes):
    return [
        data_attributes.GetArrayName(i)
        for i in range(data_attributes.GetNumberOfArrays())
    ]


def initialize_sums(data_attributes):
    sums = {}

    for name in get_array_names(data_attributes):
        arr_vtk = data_attributes.GetArray(name)
        arr_np = numpy_support.vtk_to_numpy(arr_vtk)
        sums[name] = np.zeros_like(arr_np, dtype=np.float64)

    return sums


def accumulate(data_attributes, sums, filename, association_name):
    current_names = get_array_names(data_attributes)

    if set(current_names) != set(sums.keys()):
        raise RuntimeError(
            f"{filename}: {association_name}-data arrays do not match.\n"
            f"Expected: {sorted(sums.keys())}\n"
            f"Found:    {sorted(current_names)}"
        )

    for name in sums:
        arr_vtk = data_attributes.GetArray(name)

        if arr_vtk is None:
            raise RuntimeError(
                f"{filename}: missing {association_name}-data array '{name}'"
            )

        arr_np = numpy_support.vtk_to_numpy(arr_vtk)

        if arr_np.shape != sums[name].shape:
            raise RuntimeError(
                f"{filename}: {association_name}-data array '{name}' "
                f"has shape {arr_np.shape}, expected {sums[name].shape}"
            )

        sums[name] += arr_np


def replace_with_averages(data_attributes, sums, nfiles):
    # Remove original arrays to avoid duplicate names.
    for name in list(sums.keys()):
        data_attributes.RemoveArray(name)

    # Add averaged arrays.
    for name, total in sums.items():
        avg_np = total / nfiles
        avg_vtk = numpy_support.numpy_to_vtk(avg_np, deep=True)
        avg_vtk.SetName(name)
        data_attributes.AddArray(avg_vtk)

    if sums:
        data_attributes.SetActiveScalars(next(iter(sums.keys())))


# ------------------------------------------------------------
# Read first file and initialize
# ------------------------------------------------------------

first = read_dataset(files[0])

sig0 = dataset_signature(first)
npoints = first.GetNumberOfPoints()
ncells = first.GetNumberOfCells()

point_sums = initialize_sums(first.GetPointData())
cell_sums  = initialize_sums(first.GetCellData())

print(f"Detected file type: {filetype if filetype in ('layer', 'export') else '.' + filetype}"
      + (f" {args.layer}" if filetype == "layer" else ""))
print(f"Found {len(files)} files")
print(f"Number of points: {npoints}")
print(f"Number of cells:  {ncells}")
print(f"Point-data arrays: {list(point_sums.keys())}")
print(f"Cell-data arrays:  {list(cell_sums.keys())}")


# ------------------------------------------------------------
# Accumulate over files
# ------------------------------------------------------------

for ifile, filename in enumerate(files, start=1):
    print(f"[{ifile}/{len(files)}] {filename}")

    data = read_dataset(filename)

    sig = dataset_signature(data)
    if sig != sig0:
        raise RuntimeError(
            f"{filename}: geometry/topology signature differs.\n"
            f"Expected: {sig0}\n"
            f"Found:    {sig}"
        )
    if not same_grid(data, first):
        raise RuntimeError(f"{filename}: same numbers of points and cells as {files[0]}, but another grid "
                           "(coordinates or connectivity): an average needs the same grid in every file.")

    accumulate(data.GetPointData(), point_sums, filename, "point")
    accumulate(data.GetCellData(),  cell_sums,  filename, "cell")


# ------------------------------------------------------------
# Create output from first file geometry/topology
# ------------------------------------------------------------

output = first.NewInstance()
output.DeepCopy(first)

replace_with_averages(output.GetPointData(), point_sums, len(files))
replace_with_averages(output.GetCellData(),  cell_sums,  len(files))


# ------------------------------------------------------------
# Write averaged file
# ------------------------------------------------------------

writer = Writer()
writer.SetFileName(output_name)
writer.SetInputData(output)

if filetype in ("vtk", "layer"):
    writer.SetFileTypeToBinary()
    # For debugging legacy VTK output, you can instead use:
    # writer.SetFileTypeToASCII()

if writer.Write() != 1:
    raise RuntimeError(f"Failed to write {output_name}")

print()
print(f"✅ Averaged {len(files)} files")
print(f"✅ Output written to '{output_name}'")
