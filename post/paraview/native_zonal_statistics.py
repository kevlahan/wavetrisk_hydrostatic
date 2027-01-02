#!/usr/bin/env python3
"""Compute WAVETRISK zonal climatologies directly from spherical triangular VTK layers."""

import argparse
from collections import namedtuple
from datetime import datetime, timedelta
from itertools import groupby
import math
from pathlib import Path
import shutil
import tarfile
import tempfile

import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.sparse import csr_matrix
from scipy.stats import t as student_t
from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy
from vtkmodules.vtkCommonCore import vtkCharArray
from vtkmodules.vtkCommonDataModel import VTK_TRIANGLE, vtkImageData
from vtkmodules.vtkIOLegacy import vtkDataSetReader
from vtkmodules.vtkIOXML import vtkXMLImageDataWriter

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from wt_vtk import Export, export_path  # noqa: E402

PRIMITIVES = ("Temperature", "Velocity_Zonal", "Velocity_Meridional")
FIELDS = (*PRIMITIVES[:2], "EddyKineticEnergy", "EddyHeatFlux",
          "TemperatureVariance", "EddyMomentumFlux")
PRESSURE = "ZonalSurfacePressure"
METHOD = "NativeRingDiagnosticsVersion"
SEASONS = {"spring": {3, 4, 5}, "summer": {6, 7, 8}, "fall": {9, 10, 11},
           "winter": {12, 1, 2}}
TAU = 2 * np.pi
ModelDate = namedtuple("ModelDate", "year month")
RING_CLOSURE_TOLERANCE = 1e-4


def latitude_weights(vertices, triangles, latitudes, *, source=None):
    """Return exact longitude fractions for minor great-circle triangles on each ring."""
    faces = vertices[triangles]
    normals = np.cross(faces, np.roll(faces, -1, axis=1))
    norm = np.linalg.norm(normals, axis=2)
    if np.any(norm < 1e-13):
        raise ValueError("Degenerate or antipodal triangle edge on the spherical mesh.")
    normals /= norm[..., None]
    opposite = np.einsum("ijk,ijk->ij", normals, np.roll(faces, 1, axis=1))
    if np.any(np.abs(opposite) < 1e-13):
        raise ValueError("Degenerate spherical triangle.")
    normals *= np.sign(opposite)[..., None]

    # Each triangle is contained in a spherical cap of this radius. This
    # bounds candidate latitudes even when an edge extends beyond its vertices.
    centers = faces.sum(axis=1)
    magnitudes = np.linalg.norm(centers, axis=1)
    if np.any(magnitudes < 1e-13):
        raise ValueError("Cannot determine the center of a spherical triangle.")
    centers /= magnitudes[:, None]
    radii = np.arccos(np.clip(np.einsum("ijk,ik->ij", faces, centers).min(axis=1), -1, 1))
    if np.any(radii >= np.pi / 2):
        raise ValueError("Expected triangles contained in a hemisphere.")
    center_lat = np.arcsin(np.clip(centers[:, 2], -1, 1))
    rings = np.deg2rad(latitudes)
    # An equatorial mesh edge can coincide with the ring. Use the north limit.
    rings[np.abs(rings) < 1e-13] = 1e-10
    first = np.searchsorted(rings, center_lat - radii - 1e-12)
    last = np.searchsorted(rings, center_lat + radii + 1e-12, side="right")
    counts = last - first
    starts = np.cumsum(counts) - counts
    triangles_on_rings = np.repeat(np.arange(len(faces)), counts)
    ring_ids = np.repeat(first - starts, counts) + np.arange(len(triangles_on_rings))
    order = np.argsort(ring_ids, kind="stable")
    ring_offsets = np.r_[0, np.cumsum(np.bincount(ring_ids, minlength=len(rings)))]
    triangles_on_rings = triangles_on_rings[order]

    columns, fractions = [], []
    offsets = [0]
    context = f"{source}: " if source is not None else ""
    for ring, latitude in enumerate(rings):
        candidates = triangles_on_rings[ring_offsets[ring]:ring_offsets[ring + 1]]
        n = normals[candidates]
        z, r = np.sin(latitude), np.cos(latitude)
        amplitude = r * np.hypot(n[..., 0], n[..., 1])
        phase = np.arctan2(n[..., 1], n[..., 0])
        ratio = np.full_like(amplitude, 2.0)
        np.divide(-z * n[..., 2], amplitude, out=ratio, where=amplitude > 1e-15)
        angle = np.arccos(np.clip(ratio, -1, 1))
        roots = np.concatenate((np.mod(phase - angle, TAU),
                                np.mod(phase + angle, TAU)), axis=1)
        roots[np.tile(np.abs(ratio) > 1, (1, 2))] = 0
        bounds = np.sort(np.column_stack((np.zeros(len(n)), roots, np.full(len(n), TAU))), axis=1)
        mid = (bounds[:, :-1] + bounds[:, 1:]) / 2
        points = np.stack((r * np.cos(mid), r * np.sin(mid), np.full_like(mid, z)), axis=-1)
        inside = np.all(np.einsum("ijk,ilk->ijl", points, n) >= -2e-14, axis=-1)
        covered = np.sum(np.diff(bounds, axis=1), axis=1, where=inside) / TAU
        total = covered.sum()
        error = abs(total - 1.0)
        if not np.isfinite(total) or error > RING_CLOSURE_TOLERANCE:
            raise ValueError(f"{context}latitude {latitudes[ring]:.6f}° has spherical ring coverage "
                             f"{total:.9f}; expected unity within {RING_CLOSURE_TOLERANCE:g}.")
        keep = covered > 0
        columns.append(candidates[keep])
        fractions.append(covered[keep] / total)
        offsets.append(offsets[-1] + np.count_nonzero(keep))
    return csr_matrix((np.concatenate(fractions), np.concatenate(columns), offsets),
                      shape=(len(latitudes), len(triangles)))


def read_layer(path, contents=None):
    """Grid and fields of one layer of an old export: its legacy file (path), or that file's bytes (contents)"""
    reader = vtkDataSetReader()
    if contents is None:
        reader.SetFileName(str(path))
    else:
        # The buffer stays alive through Update and VTK borrows it without copying.
        chars = vtkCharArray()
        chars.SetVoidArray(contents, len(contents), 1)
        reader.ReadFromInputStringOn()
        reader.SetInputArray(chars)
    reader.ReadAllScalarsOn()
    reader.ReadAllFieldsOn()
    reader.Update()
    data = reader.GetOutput()
    if reader.GetErrorCode() or data is None or not data.GetNumberOfCells():
        raise ValueError(f"Cannot read triangular VTK layer {path.name}.")
    points, triangles = read_grid(data, path)
    cells = data.GetCellData()
    return points, triangles, *layer_fields(path, len(triangles), cells.GetArray)


def read_grid(data, path):
    """Vertices on the unit sphere and triangles of a dataset"""
    if data.IsA("vtkPolyData"):
        cells = data.GetPolys()
    elif data.IsA("vtkUnstructuredGrid"):
        if np.any(vtk_to_numpy(data.GetCellTypesArray()) != VTK_TRIANGLE):
            raise ValueError(f"{path.name}: expected triangle cells.")
        cells = data.GetCells()
    else:
        raise ValueError(f"{path.name}: expected polygonal or unstructured VTK data.")
    if (cells.GetNumberOfCells() != data.GetNumberOfCells() or
            np.any(np.diff(vtk_to_numpy(cells.GetOffsetsArray())) != 3)):
        raise ValueError(f"{path.name}: expected only triangles.")
    triangles = vtk_to_numpy(cells.GetConnectivityArray()).reshape(-1, 3).copy()
    points = vtk_to_numpy(data.GetPoints().GetData()).astype(float)
    length = np.linalg.norm(points, axis=1)
    if np.any(~np.isfinite(length) | (length <= 0)):
        raise ValueError(f"{path.name}: invalid spherical coordinates.")
    points /= length[:, None]
    return points, triangles


def layer_fields(path, n_triangles, get):
    """Temperature, velocities and P/Ps of a layer, and Ps (None if absent); get(name): the VTK array of a field"""
    def scalar(name, *, optional=False):
        array = get(name)
        if array is None and optional:
            return None
        if (array is None or array.GetNumberOfComponents() != 1
                or array.GetNumberOfTuples() != n_triangles):
            raise ValueError(f"{path.name}: expected one cell value per triangle for {name}.")
        values = vtk_to_numpy(array).copy()
        if not np.isfinite(values).all():
            raise ValueError(f"{path.name}: {name} contains nonfinite values.")
        return values

    return [scalar(name) for name in (*PRIMITIVES, "P/Ps")], scalar("Ps", optional=True)


def archive_layers(source, run, index, nz):
    names = [f"{run}_tri_{k:03d}_{index:04d}.vtk" for k in range(1, nz + 1)]
    expected = {name: k for k, name in enumerate(names)}
    found = set()
    with tarfile.open(source, "r|gz", bufsize=256 * 1024) as archive:
        for member in archive:
            name = Path(member.name).name
            if name not in expected:
                continue
            if name in found or not member.isfile():
                raise ValueError(f"{source}: duplicate or non-regular layer {member.name}.")
            found.add(name)
            with archive.extractfile(member) as contents:
                yield expected[name], Path(name), contents
    if len(found) != nz:
        raise ValueError(f"{source}: missing layers {', '.join(sorted(expected.keys() - found))}.")


def extract_layers(source, directory, run, index, nz):
    paths = [None] * nz
    for k, name, contents in archive_layers(source, run, index, nz):
        paths[k] = directory / name
        with paths[k].open("xb") as output:
            shutil.copyfileobj(contents, output)
    return paths


def snapshot_layers(args, source, index):
    if source.suffix == ".vtp":   # current export
        export = Export(args.run, index, "tri", args.input_dir)
        if export.layers[-1] != args.nz:
            raise ValueError(f"{source}: has {export.layers[-1]} layers, but nz = {args.nz}.")
        # One pass over the file: every layer has the same grid, which is read once
        data, arrays = export.every_layer(range(1, args.nz + 1), (*PRIMITIVES, "P/Ps"), optional=("Ps",))
        points, triangles = read_grid(data, source)
        for k in range(1, args.nz + 1):
            path = Path(f"{source.name}:{k:03d}")
            yield k - 1, path, (points, triangles, *layer_fields(path, len(triangles), arrays[k].get))
    elif args.scratch_dir is not None:
        with tempfile.TemporaryDirectory(prefix="wavetrisk-native-", dir=args.scratch_dir) as tmp:
            paths = extract_layers(source, Path(tmp), args.run, index, args.nz)
            for k, path in enumerate(paths):
                yield k, path, read_layer(path)
    else:
        for k, path, contents in archive_layers(source, args.run, index, args.nz):
            yield k, path, read_layer(path, contents.read())


def native_moments(weights, primitives):
    """Integrate instantaneous means and second moments at each pressure level."""
    output = {name: np.empty((primitives.shape[1], weights.shape[0])) for name in FIELDS}
    for k, (temperature, u, v) in enumerate(primitives.transpose(1, 0, 2)):
        temperature, u, v = (x.astype(float, copy=False) for x in (temperature, u, v))
        mt, mu, mv = (weights @ x for x in (temperature, u, v))
        output["Temperature"][k] = mt
        output["Velocity_Zonal"][k] = mu
        output["TemperatureVariance"][k] = np.maximum(weights @ (temperature**2) - mt**2, 0)
        output["EddyHeatFlux"][k] = weights @ (v * temperature) - mv * mt
        output["EddyMomentumFlux"][k] = weights @ (u * v) - mu * mv
        output["EddyKineticEnergy"][k] = 0.5 * np.maximum(
            weights @ (u**2 + v**2) - mu**2 - mv**2, 0)
    return output


def validate_vertices(points, reference, path):
    if points.shape != reference.shape or not np.allclose(points, reference, rtol=0, atol=2e-7):
        raise ValueError(f"{path.name}: horizontal vertices differ between vertical layers of this snapshot.")


def sample_columns(centers, values, levels, method):
    """Values (field, layer, column) at the given P/Ps levels; centers (layer, column): P/Ps of the layers, increasing.

    "layer": the value of the layer that contains the level. "linear": linear in P/Ps between the two nearest layer centers,
    and the value of the end layer beyond the first and last center.
    """
    columns = np.arange(centers.shape[1])
    last = len(centers) - 1
    sampled = np.empty((len(values), len(levels), len(columns)), dtype=values.dtype)
    edges = 0.5 * (centers[1:] + centers[:-1]) if method == "layer" else centers
    for k, level in enumerate(levels):
        upper = np.count_nonzero(edges < level, axis=0)
        if method == "layer":
            sampled[:, k] = values[:, upper, columns]
            continue
        lower = np.maximum(upper - 1, 0)
        upper = np.minimum(upper, last)
        distance = centers[upper, columns] - centers[lower, columns]
        weight = np.divide(level - centers[lower, columns], distance, out=np.zeros(len(columns)), where=distance > 0)
        sampled[:, k] = (1 - weight) * values[:, lower, columns] + weight * values[:, upper, columns]
    return sampled


def snapshot(args, index, latitudes, sigma, cache):
    source = export_path(args.run, index, "tri", args.input_dir)
    if not source.is_file():   # old export
        source = args.input_dir / f"{args.run}_tri_{index:04d}.vtk.tgz"
    base_triangles = None
    surface_points = None
    pending_min = pending_max = None
    ps, ps_layer = None, args.nz
    # The tar member order may differ from the vertical layer order.
    for k, path, (points, triangles, values, layer_ps) in snapshot_layers(args, source, index):
        if base_triangles is None:
            base_triangles = triangles
            primitives = np.empty((3, args.nz, len(triangles)), dtype=np.result_type(*values[:3]))
            centers = np.empty((args.nz, len(triangles)))
        elif triangles is not base_triangles and not np.array_equal(triangles, base_triangles):
            raise ValueError(f"{path.name}: horizontal connectivity or vertex order differs "
                             "between vertical layers of this snapshot.")
        if k == 0:
            surface_points = points
            if pending_min is not None:
                validate_vertices(pending_min, points, path)
                validate_vertices(pending_max, points, path)
                pending_min = pending_max = None
        elif surface_points is not None:
            if points is not surface_points:
                validate_vertices(points, surface_points, path)
        elif pending_min is None:
            pending_min, pending_max = points.copy(), points.copy()
        else:
            if points.shape != pending_min.shape:
                raise ValueError(f"{path.name}: vertex count differs between vertical layers.")
            np.minimum(pending_min, points, out=pending_min)
            np.maximum(pending_max, points, out=pending_max)
        promoted = np.result_type(primitives.dtype, *values[:3])
        if promoted != primitives.dtype:
            primitives = primitives.astype(promoted)
        primitives[:, k] = values[:3]
        centers[k] = values[3]
        if layer_ps is not None and k < ps_layer:
            ps, ps_layer = layer_ps, k
    del points, triangles, values, layer_ps
    base_points = surface_points
    if np.all(np.diff(centers, axis=0) < 0):
        centers = centers[::-1]
        primitives = primitives[:, ::-1]
    if (np.any(np.diff(centers, axis=0) <= 0)
            or np.any((centers < -1e-7) | (centers > 1 + 1e-7))):
        raise ValueError(f"{source.name}: expected ordered P/Ps centers in every column.")
    sampled = sample_columns(centers, primitives, sigma, args.vertical_interpolation)
    del centers, primitives
    if args.vertical_smoothing > 0:
        gaussian_filter1d(sampled, args.vertical_smoothing, axis=1, output=sampled)
    if (not cache or not np.array_equal(cache["triangles"], base_triangles)
            or not np.array_equal(cache["vertices"], base_points)):
        cache.update(triangles=base_triangles, vertices=base_points,
                     weights=latitude_weights(base_points, base_triangles, latitudes, source=source.name))
    weights = cache["weights"]
    result = native_moments(weights, sampled)
    if ps is not None:
        if np.any(ps <= 0):
            raise ValueError(f"{source.name}: Ps must be positive.")
        result[PRESSURE] = weights @ ps
    return result


def model_date(start, days):
    """(year, month) of the day `days` after start, in the model's calendar: every year has 365 days (src/calendar.f90)."""
    first = (datetime(2001, start.month, min(start.day, 28) if start.month == 2 else start.day) - datetime(2001, 1, 1)).days
    year, day = divmod(first + days, 365)
    return ModelDate(start.year + year, (datetime(2001, 1, 1) + timedelta(days=day)).month)


def time_blocks(args):
    indices = range(args.first, args.last + 1)
    if args.season == "all":
        # A no-leap year contains a whole number of these snapshot intervals.
        per_year = 365 // args.step_days
        if 365 % args.step_days or len(indices) % per_year:
            raise ValueError("Annual archives require complete 365-day years of snapshots.")
        year = args.first_model_year or (args.first - 1) // per_year + 1
        return [(year + offset // per_year, list(indices[offset:offset + per_year]))
                for offset in range(0, len(indices), per_year)]

    months = SEASONS[args.season]

    def date(index):
        return model_date(args.start_date, index * args.step_days)

    def winter_year(day):
        return day.year + (day.month == 12)

    selected = (index for index in indices if date(index).month in months)
    blocks = []
    for year, items in groupby(selected, key=lambda index: winter_year(date(index))):
        block = list(items)
        boundary = [date(block[0] - 1), date(block[-1] + 1)]
        if not any(d.month in months and winter_year(d) == year for d in boundary):
            blocks.append((year, block))
    if not blocks:
        raise ValueError(f"No complete {args.season} seasons in the requested snapshot range.")
    if args.first_model_year is not None:
        return [(args.first_model_year + i, block) for i, (_, block) in enumerate(blocks)]
    return blocks


def write_vti(path, latitudes, sigma, fields, metadata):
    image = vtkImageData()
    image.SetDimensions(1, len(latitudes), len(sigma))
    image.SetOrigin(0, latitudes[0], sigma[0])
    image.SetSpacing(1, latitudes[1] - latitudes[0], sigma[1] - sigma[0])
    for name, values in fields.items():
        array = numpy_to_vtk(values.ravel(), deep=True)
        array.SetName(name)
        destination = image.GetFieldData() if name == PRESSURE else image.GetPointData()
        destination.AddArray(array)
    for name, values in metadata.items():
        array = numpy_to_vtk(np.asarray(values), deep=True)
        array.SetName(name)
        image.GetFieldData().AddArray(array)
    path.parent.mkdir(parents=True, exist_ok=True)
    writer = vtkXMLImageDataWriter()
    writer.SetWriteToOutputString(True)
    writer.SetInputData(image)
    if writer.Write() != 1 or writer.GetErrorCode():
        raise OSError(f"Cannot serialize {path}.")
    xml = writer.GetOutputString()
    if not xml:
        raise OSError(f"Cannot serialize {path}: VTK returned empty output.")
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.", delete=False) as tmp:
        temporary = Path(tmp.name)
    try:
        temporary.write_text(xml, encoding="utf-8")
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
    return image


def write_archive(path, staging, members):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=f".{path.name}.", delete=False) as tmp:
        temporary = Path(tmp.name)
    try:
        with tarfile.open(temporary, "w:gz", compresslevel=1) as archive:
            for member in members:
                archive.add(member, arcname=member.relative_to(staging))
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", help="prefix of the exports RUN_TTTT_tri.vtp (or old RUN_tri_TTTT.vtk.tgz)")
    p.add_argument("nz", type=int, help="number of native layers and output P/Ps levels")
    p.add_argument("season", choices=("all", *SEASONS))
    p.add_argument("first", type=int, help="first snapshot index, inclusive")
    p.add_argument("last", type=int, help="last snapshot index, inclusive")
    p.add_argument("--latitudes", type=int, default=286, help="number of interior latitude rings (default: 286)")
    p.add_argument("--step-days", type=int, default=5)
    p.add_argument("--start-date", type=datetime.fromisoformat, default=datetime(1, 3, 22))
    p.add_argument("--first-model-year", type=int)
    p.add_argument("--vertical-smoothing", type=float, default=0.0, metavar="SIGMA",
                   help="Gaussian sigma in output pressure levels (default: 0, none; 1 before version 3.1). It distorts "
                        "the profiles where they are steep, most of all at the top level")
    p.add_argument("--vertical-interpolation", choices=("linear", "layer"), default="linear",
                   help="value at a P/Ps level: linear between the layer centers (default), or that of the layer that "
                        "contains it, as before version 3.1")
    p.add_argument("--input-dir", type=Path, default=Path("."))
    p.add_argument("--output-dir", type=Path, default=Path("native_zonal"))
    p.add_argument("--scratch-dir", type=Path,
                   help="stage decompressed snapshots in this directory instead of streaming them into VTK")
    p.add_argument("--archive", type=Path, help="override output archive path")
    p.add_argument("--mpi", action="store_true", help="use MPI to process snapshots concurrently")
    a = p.parse_args()
    if Path(a.run).name != a.run or a.run in ("", ".", "..") or "_statistics_zonal_" in a.run:
        p.error("run must be a run prefix without directory components.")
    if min(a.nz, a.latitudes) < 2 or a.first < 1 or a.last < a.first or a.step_days < 1:
        p.error("Expected at least two levels and rings, positive cadence, and ordered indices starting at 1 or later.")
    if (not math.isfinite(a.vertical_smoothing) or a.vertical_smoothing < 0
            or (a.first_model_year is not None and a.first_model_year < 1)):
        p.error("Expected nonnegative vertical smoothing and a positive first model year.")
    if a.archive is not None and not a.archive.name.endswith(".tar.gz"):
        p.error("--archive must end in .tar.gz.")
    return p, a


def run(args, blocks, staging, comm):
    rank, size = (comm.rank, comm.size) if comm is not None else (0, 1)
    delta = 180 / args.latitudes
    latitudes = -90 + delta * (np.arange(args.latitudes) + 0.5)
    sigma = np.linspace(0, 1, args.nz)
    filename = f"{args.run}_statistics_zonal_{args.season}.vti"
    metadata = {METHOD: [1], "NativeVerticalSmoothing": [args.vertical_smoothing]}
    if args.vertical_interpolation == "linear":
        metadata["NativeVerticalInterpolation"] = [1]
    count = 0
    means, m2 = {}, {}
    annual, counts, members = [], [], []
    cache = {}
    for year, indices in blocks:
        block_sum = {}
        for start in range(0, len(indices), size):
            offset = start + rank
            item = snapshot(args, indices[offset], latitudes, sigma, cache) if offset < len(indices) else None
            items = comm.gather(item, root=0) if comm is not None else [item]
            if rank != 0:
                continue
            for fields in items:
                if fields is None:
                    continue
                if count == 0:
                    means = {name: np.zeros_like(value) for name, value in fields.items()}
                    m2 = {name: np.zeros_like(value) for name, value in fields.items()}
                if fields.keys() != means.keys():
                    raise ValueError("Ps availability differs between snapshots.")
                count += 1
                for name, value in fields.items():
                    difference = value - means[name]
                    means[name] += difference / count
                    m2[name] += difference * (value - means[name])
                    if name not in block_sum:
                        block_sum[name] = value.copy()
                    else:
                        block_sum[name] += value
        if rank == 0:
            n = len(indices)
            block_fields = {name: value / n for name, value in block_sum.items()}
            block_path = staging / args.run / f"year_{year:02d}" / filename
            write_vti(block_path, latitudes, sigma, block_fields,
                      dict(metadata, CIBlockSizes=[n], CIBlockCount=[1],
                           SnapshotIndexRange=[indices[0], indices[-1]]))
            annual.append(block_fields)
            counts.append(n)
            members.append(block_path)
            print(f"Computed {args.season} model year {year} from {n} snapshots.", flush=True)
    if rank != 0:
        return

    pooled = dict(means)
    for name in FIELDS:
        pooled[name + "_TimeStdDev"] = (np.sqrt(np.maximum(m2[name], 0) / (count - 1))
                                        if count > 1 else np.full_like(means[name], np.nan))
        half_width = np.full_like(means[name], np.nan)
        if len(annual) > 1:
            ss = sum(n * (block[name] - means[name])**2 for n, block in zip(counts, annual))
            half_width = student_t.ppf(0.975, len(annual) - 1) * np.sqrt(ss / ((len(annual) - 1) * count))
        pooled[name + "_CI95HalfWidth"] = half_width
    pooled_path = staging / args.run / "pooled" / filename
    image = write_vti(pooled_path, latitudes, sigma, pooled,
                      dict(metadata, CIBlockSizes=counts, CIBlockCount=[len(annual)]))
    archive_path = args.archive or args.output_dir / f"{Path(filename).stem}_native.tar.gz"
    write_archive(archive_path, staging, [pooled_path, *members])
    print(f"Saved pooled and annual zonal statistics in {archive_path}", flush=True)
    output = args.output_dir / filename
    write_vti(output, latitudes, sigma, pooled,
              dict(metadata, CIBlockSizes=counts, CIBlockCount=[len(annual)]))
    try:
        from compare_zonal_climates_uncertainty import write_climatology_convergence
    except ImportError:
        return
    report = write_climatology_convergence(output, image, "mass" if PRESSURE in pooled else "sigma")
    print(f"Saved convergence table: {report}", flush=True)


def main():
    parser, args = parse_args()
    comm = None
    if args.mpi:
        from mpi4py import MPI
        comm = MPI.COMM_WORLD
    try:
        blocks = time_blocks(args)
        if comm is None or comm.rank == 0:
            print(f"Integrating {args.latitudes} native latitude rings at {args.nz} pressure levels.", flush=True)
            with tempfile.TemporaryDirectory(prefix="wavetrisk-native-blocks-") as tmp:
                run(args, blocks, Path(tmp), comm)
        else:
            run(args, blocks, None, comm)
    except Exception as exc:
        if comm is not None:
            import traceback
            print(f"Rank {comm.rank} failed:", flush=True)
            traceback.print_exc()
            comm.Abort(1)
        if isinstance(exc, (ValueError, OSError, EOFError, tarfile.TarError, ImportError)):
            parser.error(str(exc))
        raise


if __name__ == "__main__":
    main()
