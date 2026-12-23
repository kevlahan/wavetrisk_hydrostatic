#!/usr/bin/env python3
# Area integrals and area-weighted means of the cell data of a mesh on the sphere:
#   python integrate_ex.py file.vtk|.vtp|.vtu            a per-layer file, a lon-lat file (xyz2lonlat.py) or an export
#   python integrate_ex.py <run>_<tttt>_tri.vtp --layer K layer K of a WaveTRISK export (or an old .vtk.tgz archive)
# Cell areas are areas on the sphere (spherical triangle fans), not planar areas: vtkIntegrateAttributes
# would give planar triangle areas in x, y, z and degrees^2 on a lon-lat mesh.
# The radius is that of the points (x, y, z meshes) or --radius (lon-lat meshes; default 1, the unit sphere).

import argparse
import os
import sys

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOLegacy import vtkDataSetReader
from vtkmodules.vtkIOXML import vtkXMLPolyDataReader, vtkXMLUnstructuredGridReader

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))   # wt_vtk.py, utilities.py, also when linked
from utilities import is_lonlat, sphere_cell_areas
from wt_vtk import open_export, parse_export

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument("file")
ap.add_argument("--layer", type=int, help="layer K of a WaveTRISK export")
ap.add_argument("--radius", type=float, help="sphere radius for a lon-lat mesh (default 1)")
args = ap.parse_args()

if args.layer is not None or (parse_export(args.file) and not args.file.endswith(".vtk")):
    export = open_export(args.file)
    data = export.layer(args.layer) if args.layer is not None else export.all_layers()
else:
    ext = os.path.splitext(args.file)[1].lower()
    reader = {".vtp": vtkXMLPolyDataReader, ".vtu": vtkXMLUnstructuredGridReader}.get(ext, vtkDataSetReader)()
    reader.SetFileName(args.file)
    if ext == ".vtk":
        reader.ReadAllScalarsOn()
        reader.ReadAllVectorsOn()
    reader.Update()
    data = reader.GetOutput()

if is_lonlat(data):
    radius = args.radius if args.radius is not None else 1.0
else:
    radius = float(np.linalg.norm(vtk_to_numpy(data.GetPoints().GetData()), axis=1).mean())
area = sphere_cell_areas(data) * radius**2
total = area.sum()

print(f"Area on the sphere of radius {radius:g}: {total:e} ({total / (4 * np.pi * radius**2):.6f} of the sphere)")
print(f"{'Cell data':<28} {'integral':>14} {'mean':>14}")
cd = data.GetCellData()
for i in range(cd.GetNumberOfArrays()):
    values = vtk_to_numpy(cd.GetArray(i)).astype(float)
    if values.ndim > 1:
        continue   # vectors: integrate each component separately if needed
    integral = float(np.sum(area * values))
    print(f"{cd.GetArrayName(i):<28} {integral:>14.6e} {integral / total:>14.6e}")
