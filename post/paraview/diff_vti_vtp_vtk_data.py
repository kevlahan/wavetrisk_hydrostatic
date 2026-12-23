#!/usr/bin/env pvpython
# A - B of the matching arrays of two .vtk, .vti or .vtp files, or of two WaveTRISK exports
# (<run>_<tttt>_tri.vtp or <run>_<tttt>_hex.vtu, read with wt_vtk.py):
#   diff_vti_vtp_vtk_data.py A.vtp B.vtp out.vtp              every layer's arrays
#   diff_vti_vtp_vtk_data.py A.vtp B.vtp out.vtk --layer K    layer K under the plain array names (Temperature, ...),
#                                                             as the per-layer files <run>_tri_<kkk>_<tttt>.vtk
# --layer K also reads old exports (<run>_tri_<tttt>.vtk.tgz archives).
#
# The relative L2 errors in out_errors.txt are area weighted: mesh cells (native x, y, z or lon-lat
# degrees) by their areas on the sphere, mesh points by a share of the areas of their cells, and
# zonal VTIs (x = longitude, y = latitude in degrees, z = vertical) by sin(latitude) band area times
# longitude width times vertical thickness. Field data, and datasets of other geometry, are unweighted.
# The relative Linf errors are unweighted.

import argparse
import sys
import re
import os
import numpy as np

from vtkmodules.vtkIOXML import (
    vtkXMLImageDataReader,
    vtkXMLImageDataWriter,
    vtkXMLPolyDataReader,
    vtkXMLPolyDataWriter,
    vtkXMLUnstructuredGridReader,
    vtkXMLUnstructuredGridWriter,
)
from vtkmodules.vtkIOLegacy import vtkDataSetReader, vtkDataSetWriter
from vtkmodules.util.numpy_support import vtk_to_numpy, numpy_to_vtk

sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))   # wt_vtk.py, also when this script is linked
from wt_vtk import open_export, parse_export
from utilities import sphere_cell_areas, sphere_point_areas


def dataset_type_from_extension(path):
    ext = os.path.splitext(path)[1].lower()

    if ext == ".vti":
        return "vti", vtkXMLImageDataReader, vtkXMLImageDataWriter
    if ext == ".vtp":
        return "vtp", vtkXMLPolyDataReader, vtkXMLPolyDataWriter
    if ext == ".vtu":
        return "vtu", vtkXMLUnstructuredGridReader, vtkXMLUnstructuredGridWriter
    if ext == ".vtk":
        return "vtk", vtkDataSetReader, vtkDataSetWriter

    raise ValueError(f"Unsupported extension {ext!r}; expected .vti, .vtp, .vtu or .vtk")


def read_dataset(path, Reader, dtype, layer=None):
    if layer is not None:
        return open_export(path).layer(layer)
    if parse_export(path) and not path.endswith(".vtk.tgz"):
        return open_export(path).all_layers()

    r = Reader()
    r.SetFileName(path)

    # Important for legacy .vtk files: otherwise only active/default arrays
    # may be read.
    if dtype == "vtk":
        r.ReadAllScalarsOn()
        r.ReadAllVectorsOn()
        r.ReadAllTensorsOn()
        r.ReadAllNormalsOn()
        r.ReadAllColorScalarsOn()
        r.ReadAllFieldsOn()

    r.Update()
    return r.GetOutput()


def dataset_signature(data, dtype):
    if dtype == "vti":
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


def average_fine_vti(A, B):
    """Return aligned inputs, averaging the finer image onto the coarser grid."""
    dims_a, dims_b = np.array(A.GetDimensions()), np.array(B.GetDimensions())
    if np.array_equal(dims_a, dims_b):
        return A, B

    fine, coarse, fine_label = (A, B, "A") if np.prod(dims_a) > np.prod(dims_b) else (B, A, "B")
    nf, nc = np.array(fine.GetDimensions()), np.array(coarse.GetDimensions())
    if np.any(nf < nc):
        raise ValueError("VTI resolutions are mixed across axes; no single finer file exists")

    # Points at either end of each nondegenerate axis must coincide.
    ef, ec = np.array(fine.GetExtent()), np.array(coarse.GetExtent())
    sf, sc = np.array(fine.GetSpacing()), np.array(coarse.GetSpacing())
    of, oc = np.array(fine.GetOrigin()), np.array(coarse.GetOrigin())
    for axis in range(3):
        if nc[axis] == 1:
            if nf[axis] != 1:
                raise ValueError("Cannot average a varying axis onto a singleton axis")
            continue
        for end in (0, 1):
            f = of[axis] + ef[2 * axis + end] * sf[axis]
            c = oc[axis] + ec[2 * axis + end] * sc[axis]
            if not np.isclose(f, c, rtol=1e-8, atol=1e-10):
                raise ValueError("VTI physical bounds differ")
    geographic = vti_is_geographic(coarse)
    point_weights, cell_weights = [], []
    for axis in range(3):
        if nc[axis] == 1:
            point_weights.append(np.ones((1, 1)))
            cell_weights.append(np.ones((1, 1)))
            continue
        if geographic and axis == 1:
            # Latitude: overlaps of sin(latitude), so that each coarse band receives the
            # area-weighted mean of the fine bands (and points) that it covers.
            fine_lat, coarse_lat = vti_axis(fine, 1), vti_axis(coarse, 1)
            point_weights.append(overlap_weights(np.sin(np.deg2rad(half_cell_edges(fine_lat))),
                                                 np.sin(np.deg2rad(half_cell_edges(coarse_lat)))))
            cell_weights.append(overlap_weights(np.sin(np.deg2rad(fine_lat)),
                                                np.sin(np.deg2rad(coarse_lat))))
            continue
        fine_edges = np.linspace(0.0, 1.0, nf[axis])
        coarse_edges = np.linspace(0.0, 1.0, nc[axis])
        midpoints = (coarse_edges[:-1] + coarse_edges[1:]) / 2
        groups = np.searchsorted(midpoints, fine_edges, side="left")
        weights = (groups[None, :] == np.arange(nc[axis])[:, None]).astype(float)
        point_weights.append(weights / weights.sum(axis=1, keepdims=True))
        # Exact fractional overlap of fine and coarse cells, normalized by
        # the width of each coarse cell. This also handles noninteger ratios.
        cell_weights.append(overlap_weights(fine_edges, coarse_edges))

    print(f"VTI resolution differs: averaging finer {fine_label} {tuple(map(int, nf))} "
          f"to coarser {tuple(map(int, nc))} (point neighborhood means; "
          "cell overlap-weighted means; latitude overlaps weighted by area).")
    averaged = coarse.NewInstance()
    averaged.CopyStructure(coarse)
    averaged.GetFieldData().ShallowCopy(fine.GetFieldData())

    for kind in ("Point", "Cell"):
        source = getattr(fine, f"Get{kind}Data")()
        target = getattr(averaged, f"Get{kind}Data")()
        shape_f = nf if kind == "Point" else np.maximum(nf - 1, 1)
        shape_c = nc if kind == "Point" else np.maximum(nc - 1, 1)
        for name, arr in list_arrays(source):
            values = vtk_to_numpy(arr).reshape((-1, arr.GetNumberOfComponents()))
            if not np.issubdtype(values.dtype, np.number):
                raise ValueError(f"Cannot average nonnumeric {kind}Data array {name!r}")
            components = arr.GetNumberOfComponents()
            cube = np.stack([values[:, j].reshape(tuple(shape_f), order="F")
                             for j in range(components)], axis=-1)
            result = cube.astype(np.float64)
            for axis, weights in enumerate(cell_weights if kind == "Cell" else point_weights):
                result = np.moveaxis(np.tensordot(weights, result, axes=(1, axis)), 0, axis)
            flattened = np.column_stack([result[..., j].ravel(order="F")
                                         for j in range(components)])
            converted = numpy_to_vtk(flattened, deep=True)
            converted.SetName(name)
            target.AddArray(converted)
    return (averaged, B) if fine_label == "A" else (A, averaged)


def vti_axis(image, axis):
    """Coordinates of the points of an image along one axis."""
    extent = image.GetExtent()
    return image.GetOrigin()[axis] + image.GetSpacing()[axis] * np.arange(
        extent[2 * axis], extent[2 * axis + 1] + 1)


def vti_is_geographic(image):
    """A zonal or lon-lat VTI: y is latitude in degrees and x, if it varies, longitude."""
    lat, lon = vti_axis(image, 1), vti_axis(image, 0)
    return (lat.min() >= -90 - 1e-9 and lat.max() <= 90 + 1e-9
            and (len(lon) == 1 or (lon.min() >= -360 - 1e-9 and lon.max() <= 360 + 1e-9)))


def half_cell_edges(nodes):
    """Edges of the cells around each point: midpoints, and the end points themselves."""
    return np.r_[nodes[0], (nodes[:-1] + nodes[1:]) / 2, nodes[-1]]


def overlap_weights(fine_edges, coarse_edges):
    """Fraction of each fine interval in each coarse interval, normalized by the coarse width.
    Rows are coarse intervals. Edges are increasing and share the same end points."""
    left = np.maximum(fine_edges[None, :-1], coarse_edges[:-1, None])
    right = np.minimum(fine_edges[None, 1:], coarse_edges[1:, None])
    return np.maximum(0.0, right - left) / np.diff(coarse_edges)[:, None]


def vti_weights(image, kind):
    """Area times thickness of the point or cell neighbourhoods of a geographic VTI, in VTK order."""
    widths = []
    for axis in range(3):
        nodes = vti_axis(image, axis)
        if len(nodes) == 1:
            widths.append(np.ones(1))
            continue
        edges = half_cell_edges(nodes) if kind == "Point" else nodes
        if axis == 1:
            edges = np.sin(np.deg2rad(edges))
        widths.append(np.abs(np.diff(edges)))
    # x varies fastest in VTK order.
    return np.einsum("i,j,k->kji", *widths).ravel()


def area_weights(data, dtype, kind):
    """Weight of each tuple of the point or cell data of a dataset, or None (unweighted)."""
    if kind == "Field" or getattr(data, f"Get{kind}Data")().GetNumberOfArrays() == 0:
        return None
    try:
        if dtype == "vti":
            return vti_weights(data, kind) if vti_is_geographic(data) else None
        cell_area = sphere_cell_areas(data)
        return cell_area if kind == "Cell" else sphere_point_areas(data, cell_area)
    except (AttributeError, ValueError) as e:
        print(f"WARNING: unweighted L2 errors for {kind}Data ({e})", file=sys.stderr)
        return None


def list_arrays(dobj):
    return [
        (dobj.GetArray(i).GetName(), dobj.GetArray(i))
        for i in range(dobj.GetNumberOfArrays())
    ]


def canon(name):
    if name is None:
        return ""
    s = name.strip().lower()
    s = re.sub(r"[_\-\s/]+", "", s)
    s = re.sub(r"[^0-9a-z]+", "", s)
    return s


def build_map(dobj, label, strict_dupes=False):
    m = {}

    for name, arr in list_arrays(dobj):
        k = canon(name)

        if k in m:
            msg = (
                f"{label}: duplicate canonical key {k!r} for "
                f"{m[k][0]!r} and {name!r}. Keeping first."
            )
            if strict_dupes:
                raise RuntimeError(msg)
            print("WARNING:", msg, file=sys.stderr)
            continue

        m[k] = (name, arr)

    return m


def subtract_arrays(arrA, arrB, out_name):
    nA, nB = arrA.GetNumberOfTuples(), arrB.GetNumberOfTuples()
    cA, cB = arrA.GetNumberOfComponents(), arrB.GetNumberOfComponents()

    if nA != nB or cA != cB:
        raise ValueError(
            f"shape mismatch tuples/components: "
            f"A=({nA},{cA}) B=({nB},{cB})"
        )

    a = vtk_to_numpy(arrA)
    b = vtk_to_numpy(arrB)

    dt = np.result_type(a.dtype, b.dtype, np.float32)
    d = a.astype(dt, copy=False) - b.astype(dt, copy=False)

    out = numpy_to_vtk(d, deep=True)
    out.SetNumberOfComponents(cA)
    out.SetName(out_name)

    return out


def normalized_errors(a, b, weights=None):
    """Relative L2 error (weighted by the area of each tuple, if weights are given) and Linf error."""
    na = vtk_to_numpy(a)
    nb = vtk_to_numpy(b)

    if na.shape != nb.shape:
        raise ValueError(f"shape mismatch {na.shape} vs {nb.shape}")

    da = na.ravel()
    db = nb.ravel()
    diff = da - db

    diff_f = diff.astype(np.float64, copy=False)
    da_f = da.astype(np.float64, copy=False)

    if weights is None:
        num_l2 = float(np.linalg.norm(diff_f))
        den_l2 = float(np.linalg.norm(da_f))
    else:
        if len(weights) != a.GetNumberOfTuples():
            raise ValueError(f"{len(weights)} weights for {a.GetNumberOfTuples()} tuples")
        w = np.repeat(weights, a.GetNumberOfComponents())
        num_l2 = float(np.sqrt(np.sum(w * diff_f ** 2)))
        den_l2 = float(np.sqrt(np.sum(w * da_f ** 2)))

    num_inf = float(np.max(np.abs(diff_f))) if diff_f.size else 0.0
    den_inf = float(np.max(np.abs(da_f))) if da_f.size else 0.0

    def safe_div(num, den):
        if den == 0.0:
            return 0.0 if num == 0.0 else float("inf")
        return num / den

    return safe_div(num_l2, den_l2), safe_div(num_inf, den_inf)


def process(label, DA_A, DA_B, DA_out, args, err_fh, weights=None):
    mapA = build_map(DA_A, label + " A", strict_dupes=args.strict_dupes)
    mapB = build_map(DA_B, label + " B", strict_dupes=args.strict_dupes)

    keys = sorted(set(mapA.keys()) & set(mapB.keys()))

    if args.list:
        print(f"{label} matched arrays ({len(keys)}):")
        for k in keys:
            nA, a = mapA[k]
            nB, b = mapB[k]
            print(
                f"  {nA!r}  <->  {nB!r}   "
                f"(key={k!r}, tuples={a.GetNumberOfTuples()}, "
                f"components={a.GetNumberOfComponents()})"
            )
        return 0

    ok = 0
    skip = 0

    for k in keys:
        nA, a = mapA[k]
        nB, b = mapB[k]

        try:
            DA_out.AddArray(subtract_arrays(a, b, nA))

            l2n, linfn = normalized_errors(a, b, weights)
            if err_fh is not None:
                err_fh.write(
                    f"{label + ':' + nA:<40} "
                    f"{l2n:>14.8e} "
                    f"{linfn:>14.8e}\n"
                )

            ok += 1

        except Exception as e:
            skip += 1
            msg = f"{label}: skipping {nA!r} <-> {nB!r}: {e}"
            if args.strict:
                raise RuntimeError(msg) from e
            print("WARNING:", msg, file=sys.stderr)

    onlyA = sorted(set(mapA.keys()) - set(mapB.keys()))
    onlyB = sorted(set(mapB.keys()) - set(mapA.keys()))

    print(f"{label}: wrote {ok} arrays (skipped {skip}).")

    if onlyA:
        print(
            f"{label}: unmatched in A ({len(onlyA)}): "
            + ", ".join(mapA[k][0] for k in onlyA),
            file=sys.stderr,
        )

    if onlyB:
        print(
            f"{label}: unmatched in B ({len(onlyB)}): "
            + ", ".join(mapB[k][0] for k in onlyB),
            file=sys.stderr,
        )

    return 0


def main():
    ap = argparse.ArgumentParser(
        description="Subtract matching arrays in A-B for .vtk, .vti, or .vtp files."
    )
    ap.add_argument("A")
    ap.add_argument("B")
    ap.add_argument("out")
    ap.add_argument("--mode", choices=["point", "cell", "field", "all"], default="all")
    ap.add_argument("--strict", action="store_true")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--strict-dupes", action="store_true")
    ap.add_argument("--layer", type=int,
                    help="A and B are WaveTRISK exports: difference of layer K, written as .vtk")
    ap.add_argument(
        "--ascii",
        action="store_true",
        help="For legacy .vtk output, write ASCII instead of binary.",
    )

    args = ap.parse_args()

    if args.layer is not None:
        for path in (args.A, args.B):
            if not parse_export(path):
                raise RuntimeError(f"--layer: {path} is not a WaveTRISK export")
        dtypeA = dtypeB = "vtk"   # one layer of an export is an old per-layer .vtk dataset
        ReaderA = ReaderB = None
    else:
        dtypeA, ReaderA, _ = dataset_type_from_extension(args.A)
        dtypeB, ReaderB, _ = dataset_type_from_extension(args.B)
    dtypeO, _, WriterO = dataset_type_from_extension(args.out)

    if dtypeA != dtypeB:
        raise RuntimeError(
            f"Input types differ: {args.A} is .{dtypeA}, {args.B} is .{dtypeB}"
        )

    if dtypeO != dtypeA:
        raise RuntimeError(
            f"Output extension must match input type: expected .{dtypeA}"
        )

    A = read_dataset(args.A, ReaderA, dtypeA, args.layer)
    B = read_dataset(args.B, ReaderB, dtypeB, args.layer)

    if dtypeA == "vti" and args.mode in ("point", "cell", "all"):
        A, B = average_fine_vti(A, B)

    if args.mode in ("point", "cell", "all"):
        sigA = dataset_signature(A, dtypeA)
        sigB = dataset_signature(B, dtypeB)

        if sigA != sigB:
            msg = (
                "Dataset mismatch. Geometry/topology signatures differ.\n"
                f"A signature: {sigA}\n"
                f"B signature: {sigB}"
            )

            if args.strict:
                raise RuntimeError(msg)

            print("ERROR:", msg, file=sys.stderr)
            return 2

    output = A.NewInstance()
    output.ShallowCopy(A)

    # Write only difference arrays, not original arrays.
    output.GetPointData().Initialize()
    output.GetCellData().Initialize()
    output.GetFieldData().Initialize()

    base, _ = os.path.splitext(args.out)
    err_path = base + "_errors.txt"

    err_fh = None
    if not args.list:
        err_fh = open(err_path, "w", encoding="utf-8")
        err_fh.write("Field                                   rel l2 err    rel linf err\n")

    try:
        if args.mode in ("point", "all"):
            process(
                "PointData",
                A.GetPointData(),
                B.GetPointData(),
                output.GetPointData(),
                args,
                err_fh,
                area_weights(A, dtypeA, "Point"),
            )

        if args.mode in ("cell", "all"):
            process(
                "CellData",
                A.GetCellData(),
                B.GetCellData(),
                output.GetCellData(),
                args,
                err_fh,
                area_weights(A, dtypeA, "Cell"),
            )

        if args.mode in ("field", "all"):
            process(
                "FieldData",
                A.GetFieldData(),
                B.GetFieldData(),
                output.GetFieldData(),
                args,
                err_fh,
            )

        if args.list:
            return 0

        w = WriterO()
        w.SetFileName(args.out)
        w.SetInputData(output)

        if dtypeO == "vtk":
            if args.ascii:
                w.SetFileTypeToASCII()
            else:
                w.SetFileTypeToBinary()

        if w.Write() != 1:
            raise RuntimeError(f"Failed to write {args.out}")

        print(f"Wrote: {args.out}")

        if err_fh is not None:
            err_fh.flush()
            err_fh.close()
            print(f"Wrote: {err_path}")

        return 0

    finally:
        if err_fh is not None and not err_fh.closed:
            err_fh.close()


if __name__ == "__main__":
    raise SystemExit(main())
