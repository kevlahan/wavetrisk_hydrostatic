"""Writes layers of a WaveTRISK export as separate legacy VTK files, one per layer, as the model wrote them before the
current format (<run>_tri_<kkk>_<tttt>.vtk, binary big-endian, grid and all twelve fields in every file): for viewing a
single layer on its own, or for tools that need such files. The bytes are those the old writer produced from the same
data; Penalization is the layer's own mask (the old files held layer 1's mask in every layer).

usage: python wt_vtk_expand.py RUN T1 [T2] [--layers 1,5,60] [--grid tri|hex] [--dir DIR] [--out DIR]
"""
import argparse
import sys
from pathlib import Path

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wt_vtk import Export, old_layer_name  # noqa: E402

VTK_POLYGON = 7


def legacy_bytes(data, grid):
    """The old writer's file for one layer (dataset with the old array names and order)"""
    ncell = data.GetNumberOfCells()
    points = vtk_to_numpy(data.GetPoints().GetData()).astype(">f4")
    cd = data.GetCellData()
    out = [b"# vtk DataFile Version 2.0\n", b"WAVETRISK adaptive data\n", b"BINARY\n"]
    if grid == "tri":
        conn = vtk_to_numpy(data.GetPolys().GetConnectivityArray()).reshape(ncell, 3)
        out += [b"DATASET POLYDATA\n", f"POINTS {data.GetNumberOfPoints():12d} float\n".encode(), points.tobytes(),
                f"POLYGONS {ncell:12d}{4 * ncell:12d}\n".encode(),
                np.column_stack([np.full(ncell, 3), conn]).astype(">i4").tobytes()]
    else:
        ids = np.arange(6 * ncell).reshape(ncell, 6)
        out += [b"DATASET UNSTRUCTURED_GRID\n", f"POINTS {6 * ncell:12d} float\n".encode(), points.tobytes(),
                f"CELLS {ncell:12d}{7 * ncell:12d}\n".encode(),
                np.column_stack([np.full(ncell, 6), ids]).astype(">i4").tobytes(),
                f"CELL_TYPES {ncell:12d}\n".encode(), np.full(ncell, VTK_POLYGON, dtype=">i4").tobytes()]
    out.append(f"CELL_DATA {ncell:12d}\n".encode())
    for i in range(cd.GetNumberOfArrays()):
        a = cd.GetArray(i)
        name = a.GetName()
        if name == "Level":
            out += [b"SCALARS Level int\n", b"LOOKUP_TABLE default\n", vtk_to_numpy(a).astype(">i4").tobytes()]
        else:
            out += [f"SCALARS {name} float\n".encode(), b"LOOKUP_TABLE default\n", vtk_to_numpy(a).astype(">f4").tobytes()]
    return b"".join(out)


def expand(run, t, layers=None, grid="tri", directory=".", out=".", quiet=False):
    e = Export(run, t, grid, directory)
    if e.format != "xml":
        raise SystemExit(f"{run} export {t}: already in the old per-layer format")
    written = []
    for k in (layers if layers is not None else e.layers):
        path = Path(out) / old_layer_name(run, k, t, grid)
        path.write_bytes(legacy_bytes(e.layer(k), grid))
        written.append(path)
        if not quiet:
            print(path)
    return written


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run")
    p.add_argument("t1", type=int)
    p.add_argument("t2", type=int, nargs="?")
    p.add_argument("--layers", help="comma-separated layer numbers (default: all)")
    p.add_argument("--grid", default="tri", choices=("tri", "hex"))
    p.add_argument("--dir", default=".", help="directory of the export")
    p.add_argument("--out", default=".", help="directory for the layer files")
    a = p.parse_args()
    layers = [int(x) for x in a.layers.split(",")] if a.layers else None
    Path(a.out).mkdir(parents=True, exist_ok=True)
    for t in range(a.t1, (a.t2 if a.t2 is not None else a.t1) + 1):
        expand(a.run, t, layers, a.grid, a.dir, a.out)


if __name__ == "__main__":
    main()
