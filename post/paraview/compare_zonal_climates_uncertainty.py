#!/usr/bin/env python3
"""Compare low-resolution and high adaptive climatologies against a high uniform reference.

Use the same season (or all), snapshot range, and diagnostic definitions
in all three zonal statistics archives.
For separate files, supply three pooled VTIs and --annual-means-dir.

Example:
  python compare_zonal_climates_uncertainty.py SimpleJ5Z30_statistics_zonal_all.tar.gz \
      SimpleJ5J7Z30_statistics_zonal_all.tar.gz SimpleJ7Z30_statistics_zonal_all.tar.gz

Pass runs in the order low resolution, high adaptive, high non-adaptive
reference (e.g. J6, J6J9, J9). By default, compare on the input grid with
the most latitude bands, preferring the reference when tied. Use
--target-grid low for the coarse-grid comparison. Treat
each VTI point value as representative of a band extending halfway to the
neighboring latitudes. Remap band values by spherical area of overlap,
independently at each P/Ps level. When mapping J5 to J7, the overlap
remap treats each J5 band as piecewise constant. It adds no resolved scales.
Remapping acts on the saved eddy diagnostics, which already include the
resolved eddy activity of each simulation.

Print the table and save it as CSV and plain text. --output sets the CSV
path (default: zonal_climate_comparison.csv). The text report uses the same
base name with a .txt extension.

Each row describes one diagnostic:

  RMS_Error_Low, RMS_Error_Adaptive: weighted RMS errors against the reference
    climatology, in the field's units.

  Gain: RMS_Error_Low minus RMS_Error_Adaptive, in the same units. Positive favors the adaptive run.

  RMS_Reference (Ref RMS): weighted RMS amplitude of the reference
    climatology on the same grid and valid cells used for both errors.

  Low_Error_pct_of_Ref (Low/Ref %) and Adaptive_Error_pct_of_Ref (Adapt/Ref %):
    the two RMS errors as percentages of RMS_Reference.

  Gain_CI95_Low, Gain_CI95_High: approximate 95% bootstrap interval for Gain.

  GainStatus: Significant gain or Significant loss if the individual-field
    95% interval excludes zero, and Unresolved if it includes zero.

  Reduction_pct: 100 * Gain / RMS_Error_Low. For example, 25 means the adaptive
    discrepancy is 25% smaller; negative means it is larger. Undefined (nan)
    for a zero low-resolution error.

  Coverage_pct: fraction of the total spatial weight used by BOTH RMS
    calculations. A band/level requires complete finite coverage in all runs.

Default weights are spherical latitude-band area times P/Ps thickness
times J7 climatological surface pressure. The weights are fixed across
both errors and all bootstrap draws. Use --weighting sigma for area times
P/Ps thickness alone. Each diagnostic uses all common valid cells. The
scores quantify agreement of the supplied finite-period means with J7.
Pointwise confidence half-widths are not thresholds for these comparisons
and cannot give a confidence interval on Gain without spatial covariance
information. The confidence interval resamples entire annual or seasonal maps.

The bootstrap expects independent stationary runs and
approximately independent temporal blocks. Use --block-years 2 as a sensitivity
check. See annual_climatology_README.md for the directory layout and limitations.
Archive mode automatically uses the retained years stored in the archives.
Use three archives for the same season, or three archives for all-year means.
"""
import argparse
import csv
import json
import re
import shutil
import tarfile
from contextlib import nullcontext
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOXML import vtkXMLImageDataReader

FIELDS = {
    "Temperature": "K",
    "Velocity_Zonal": "m/s",
    "EddyKineticEnergy": "m^2/s^2",
    "EddyHeatFlux": "K m/s",
    "TemperatureVariance": "K^2",
    "EddyMomentumFlux": "m^2/s^2",
}
NATIVE_METHOD = "NativeRingDiagnosticsVersion"


def native_settings(image, path):
    data = image.GetFieldData()
    version = data.GetArray(NATIVE_METHOD)
    if version is None:
        return None
    smoothing = data.GetArray("NativeVerticalSmoothing")
    if (version.GetNumberOfValues() != 1 or version.GetTuple1(0) != 1
            or smoothing is None or smoothing.GetNumberOfValues() != 1
            or not np.isfinite(smoothing.GetTuple1(0)) or smoothing.GetTuple1(0) < 0):
        raise ValueError(f"{path}: invalid or unsupported native zonal diagnostic metadata.")
    interpolation = data.GetArray("NativeVerticalInterpolation")   # absent: value of the layer that contains the level
    return smoothing.GetTuple1(0), 0 if interpolation is None else int(interpolation.GetTuple1(0))


def validate_latitudes(lat, native, path):
    if native is None:
        valid = np.all(np.diff(lat) > 0) and np.allclose(lat[[0, -1]], [-90, 90])
    else:
        expected = -90 + (np.arange(lat.size) + 0.5) * (180 / lat.size)
        valid = np.allclose(lat, expected, rtol=0, atol=1e-6)
    if not valid:
        raise ValueError(f"{path}: expected uniform global latitudes "
                         f"{'at interior ring centers' if native is not None else 'from -90 to 90 degrees'}.")


def read_means(path, *, include_native=False):
    reader = vtkXMLImageDataReader()
    if not path.is_file() or not reader.CanReadFile(str(path)):
        raise ValueError(f"Cannot read {path}")
    reader.SetFileName(str(path))
    reader.Update()
    image = reader.GetOutput()
    nx, ny, nz = image.GetDimensions()
    if reader.GetErrorCode() or nx != 1 or min(ny, nz) < 2:
        raise ValueError(f"{path}: expected a zonal VTI of dimensions (1, nlat, nz)")
    extent = image.GetExtent()
    origin = image.GetOrigin()
    spacing = image.GetSpacing()
    lat = origin[1] + spacing[1] * (extent[2] + np.arange(ny))
    sigma = origin[2] + spacing[2] * (extent[4] + np.arange(nz))
    native = native_settings(image, path)
    validate_latitudes(lat, native, path)
    if not np.all(np.diff(sigma) > 0) or not np.allclose(sigma[[0, -1]], [0, 1]):
        raise ValueError(f"{path}: expected increasing P/Ps levels spanning [0, 1]")
    fields = {}
    for name in FIELDS:
        array = image.GetPointData().GetArray(name)
        if array is None or array.GetNumberOfComponents() != 1 or array.GetNumberOfTuples() != ny * nz:
            raise ValueError(f"{path}: missing or malformed scalar mean field {name}")
        fields[name] = vtk_to_numpy(array).reshape(nz, ny).astype(float)
    return (lat, sigma, fields, native) if include_native else (lat, sigma, fields)


def edges(nodes, first, last):
    return np.r_[first, (nodes[:-1] + nodes[1:]) / 2, last]


def area_edges(lat):
    # Ring area is proportional to sin(north edge) minus sin(south edge).
    return np.sin(np.deg2rad(edges(lat, -90, 90)))


def band_weights(source_lat, target_lat):
    src, dst = area_edges(source_lat), area_edges(target_lat)
    north = np.minimum(dst[1:, None], src[None, 1:])
    south = np.maximum(dst[:-1, None], src[None, :-1])
    return np.maximum(north - south, 0) / np.diff(dst)[:, None]


def coarsen(field, overlap):
    valid = np.isfinite(field)
    averaged = np.where(valid, field, 0) @ overlap.T
    # Reject a target band if any contributing source band is missing.
    missing = (~valid).astype(float) @ overlap.T
    averaged[missing > 0] = np.nan
    return averaged


def surface_pressure_profile(image, path, *, allow_projected_ps=False):
    """Read a zonal surface-pressure profile on the image's latitude grid."""
    _, ny, nz = image.GetDimensions()
    array = image.GetFieldData().GetArray("ZonalSurfacePressure")
    if array is not None:
        if array.GetNumberOfComponents() != 1 or array.GetNumberOfTuples() != ny:
            raise ValueError(f"{path}: ZonalSurfacePressure must contain one value per latitude.")
        profile = vtk_to_numpy(array).astype(float, copy=True)
    elif allow_projected_ps and (array := image.GetPointData().GetArray("Ps")) is not None:
        if array.GetNumberOfComponents() != 1 or array.GetNumberOfTuples() != ny * nz:
            raise ValueError(f"{path}: malformed projected Ps array.")
        values = vtk_to_numpy(array).reshape(nz, ny)
        present = np.isfinite(values) & (values > 0)
        bottom = nz - 1 - np.argmax(present[::-1], axis=0)
        profile = np.where(present.any(axis=0), values[bottom, np.arange(ny)], np.nan)
    else:
        raise ValueError(f"{path}: missing ZonalSurfacePressure. Use updated statistics "
                         "or --weighting sigma. For the gain analysis you can also supply "
                         "a matching J7 --reference-pressure-vti.")
    if not np.all(np.isfinite(profile) & (profile > 0)):
        raise ValueError(f"{path}: surface pressure must be finite and positive in every latitude band.")
    return profile


def spatial_weights(lat, sigma, surface_pressure=None):
    area = np.diff(area_edges(lat))
    if surface_pressure is not None:
        area = area * surface_pressure
    return np.outer(np.diff(edges(sigma, 0, 1)), area)


def weighted_percentile(values, weights, fraction):
    """Inverse weighted empirical CDF for finite values and positive weights."""
    order = np.argsort(values)
    cumulative = np.cumsum(weights[order])
    index = np.searchsorted(cumulative, fraction * cumulative[-1], side="left")
    return float(values[order[index]])


def convergence_rows(datasets, weights, weighting):
    """Summarize pointwise half-widths on a common mask for each field."""
    rows = []
    for name, unit in FIELDS.items():
        pairs = [(arrays.get(name), arrays.get(f"{name}_CI95HalfWidth"))
                 for _, arrays in datasets]
        valid = np.ones(weights.shape, dtype=bool)
        for mean, half in pairs:
            if mean is None or half is None:
                valid.fill(False)
                break
            valid &= np.isfinite(mean) & np.isfinite(half) & (half >= 0)
        w = weights[valid]
        coverage = 100 * w.sum() / weights.sum()
        for (label, _), (mean, half) in zip(datasets, pairs):
            rms_mean = rms_half = p90_half = relative = np.nan
            if w.size:
                rms_mean = np.sqrt(np.average(mean[valid]**2, weights=w))
                rms_half = np.sqrt(np.average(half[valid]**2, weights=w))
                p90_half = weighted_percentile(half[valid], w, .9)
                if rms_mean > 0:
                    relative = 100 * rms_half / rms_mean
            rows.append(dict(Dataset=label, Field=name, Units=unit, Weighting=weighting,
                             RMSMean=rms_mean, RMSPointwiseH95=rms_half,
                             P90PointwiseH95=p90_half, RelativeH95_pct=relative,
                             Coverage_pct=coverage))
    return rows


def write_convergence_report(path, rows):
    def number(value):
        return f"{value:.6g}" if np.isfinite(value) else "N/A"

    with path.open("w", encoding="utf-8") as stream:
        print("Spatial summaries of pointwise 95% confidence half-widths", file=stream)
        print(f"Weighting: {rows[0]['Weighting']}; H is the pointwise 95% half-width.", file=stream)
        print("Relative uncertainty is 100 times RMS(H) / RMS(M).", file=stream)
        for dataset in dict.fromkeys(row["Dataset"] for row in rows):
            print(f"\n{dataset}", file=stream)
            print(f"{'Field':22} {'Units':10} {'RMS(M)':>12} {'RMS(H)':>12} "
                  f"{'P90(H)':>12} {'Relative %':>12} {'Coverage %':>12}", file=stream)
            for row in rows:
                if row["Dataset"] != dataset:
                    continue
                values = [number(row[key]) for key in (
                    "RMSMean", "RMSPointwiseH95", "P90PointwiseH95", "RelativeH95_pct", "Coverage_pct")]
                print(f"{row['Field']:22} {row['Units']:10}" +
                      "".join(f" {value:>12}" for value in values), file=stream)


def write_climatology_convergence(path, image, weighting):
    """Write the convergence table directly from a pooled zonal VTI image."""
    _, ny, nz = image.GetDimensions()
    origin, spacing, extent = image.GetOrigin(), image.GetSpacing(), image.GetExtent()
    lat = origin[1] + spacing[1] * (extent[2] + np.arange(ny))
    sigma = origin[2] + spacing[2] * (extent[4] + np.arange(nz))
    pressure = surface_pressure_profile(image, path) if weighting == "mass" else None
    weights = spatial_weights(lat, sigma, pressure)
    arrays = {}
    for field in FIELDS:
        for name in (field, f"{field}_CI95HalfWidth"):
            array = image.GetPointData().GetArray(name)
            if array is not None:
                arrays[name] = vtk_to_numpy(array).reshape(nz, ny)
    report = path.with_name(path.stem.replace("_statistics_zonal_", "_climatology_")
                            + "_convergence.txt")
    write_convergence_report(report, convergence_rows([(str(path), arrays)], weights, weighting))
    return report


def fixed_reference_weights(lat, sigma, pressure_path, *, allow_projected_ps=False):
    reader = vtkXMLImageDataReader()
    if not pressure_path.is_file() or not reader.CanReadFile(str(pressure_path)):
        raise ValueError(f"Cannot read reference pressure VTI {pressure_path}.")
    reader.SetFileName(str(pressure_path))
    reader.Update()
    image = reader.GetOutput()
    nx, ny, nz = image.GetDimensions()
    if reader.GetErrorCode() or nx != 1 or ny < 2 or nz < 1:
        raise ValueError(f"{pressure_path}: expected a zonal VTI with dimensions (1, nlat, nz).")
    origin, spacing, extent = image.GetOrigin(), image.GetSpacing(), image.GetExtent()
    source_lat = origin[1] + spacing[1] * (extent[2] + np.arange(ny))
    validate_latitudes(source_lat, native_settings(image, pressure_path), pressure_path)
    if nz > 1 and spacing[2] <= 0:
        raise ValueError(f"{pressure_path}: reference levels must increase from top to bottom.")
    profile = surface_pressure_profile(image, pressure_path, allow_projected_ps=allow_projected_ps)
    reference_pressure = coarsen(profile[None, :], band_weights(source_lat, lat))[0]
    return spatial_weights(lat, sigma, reference_pressure)


def plot_differences(path, lat, sigma, name, unit, differences):
    from matplotlib.figure import Figure

    fig = Figure(figsize=(10, 4), layout="constrained")
    panels = fig.subplots(1, 2, sharex=True, sharey=True)
    finite = differences[np.isfinite(differences)]
    limit = np.max(np.abs(finite)) if finite.size else 0
    for ax, values, label in zip(panels, differences, ("Low − reference", "Adaptive − reference")):
        ax.set_facecolor("0.83")
        mesh = ax.pcolormesh(edges(lat, -90, 90), edges(sigma, 0, 1), values,
                             cmap="RdBu_r", vmin=-(limit or 1), vmax=limit or 1,
                             shading="flat")
        ax.set(xlabel="Latitude [°]", ylim=(1, 0), xticks=range(-90, 91, 30))
        ax.text(0.02, 0.97, label, transform=ax.transAxes, va="top",
                bbox=dict(facecolor="white", edgecolor="none", alpha=0.85))
    panels[0].set_ylabel(r"$P/P_s$")
    labels = {"TemperatureVariance": "Eddy temperature variance",
              "Temperature": "Temperature", "Velocity_Zonal": "Zonal velocity",
              "EddyKineticEnergy": "Eddy kinetic energy", "EddyHeatFlux": "Eddy heat flux",
              "EddyMomentumFlux": "Eddy momentum flux"}
    bar = fig.colorbar(mesh, ax=panels.tolist(), label=f"{labels[name]} difference [{unit}]")
    if not limit:
        bar.set_ticks([0] if finite.size else [])
    fig.savefig(path, dpi=200)


def finest_grid_index(grids):
    """Choose the finest saved latitude grid, with ties favoring the reference."""
    return max(range(len(grids)), key=lambda i: (grids[i][0].size, i))


def compare(paths, plot_prefix=None, *, weights=None, target_index=None):
    grids = [read_means(path, include_native=True) for path in paths]
    settings = [grid[3] for grid in grids]
    if any(value is not None for value in settings):
        if any(value is None for value in settings) or len(set(settings)) != 1:
            raise ValueError("Native gain requires three native archives with identical vertical smoothing and interpolation.")
        if any(not np.array_equal(grid[0], grids[0][0]) for grid in grids[1:]):
            raise ValueError("Native gain requires the same latitude rings in all three runs; use the same --latitudes.")
    if target_index is None:
        target_index = finest_grid_index(grids)
    lat, sigma, _, _ = grids[target_index]
    mapped = []
    for path, (source_lat, source_sigma, fields, native) in zip(paths, grids):
        if source_sigma.shape != sigma.shape or not np.allclose(source_sigma, sigma):
            raise ValueError(f"{path}: P/Ps levels differ from the target grid")
        if source_lat.size < grids[0][0].size:
            raise ValueError(f"{path}: fewer latitudes than the low-resolution run; check input order")
        if native is not None:
            mapped.append(fields)
        else:
            overlap = band_weights(source_lat, lat)
            mapped.append({name: coarsen(values, overlap) for name, values in fields.items()})

    if weights is None:
        weights = spatial_weights(lat, sigma)
    rows = []
    for name, unit in FIELDS.items():
        coarse, adaptive, reference = [fields[name] for fields in mapped]
        valid = np.isfinite(coarse) & np.isfinite(adaptive) & np.isfinite(reference)
        differences = np.stack((coarse - reference, adaptive - reference))
        differences[:, ~valid] = np.nan
        if plot_prefix is not None:
            path = plot_prefix.with_name(f"{plot_prefix.name}_{name}.png")
            plot_differences(path, lat, sigma, name, unit, differences)
        w = weights[valid]
        e5 = ea = reference_rms = np.nan
        if w.size:
            e5 = np.sqrt(np.average(differences[0][valid]**2, weights=w))
            ea = np.sqrt(np.average(differences[1][valid]**2, weights=w))
            reference_rms = np.sqrt(np.average(reference[valid]**2, weights=w))
        gain = e5 - ea
        reduction = 100 * gain / e5 if e5 > 0 else np.nan
        rows.append(dict(Field=name, Units=unit, RMS_Error_Low=e5, RMS_Error_Adaptive=ea, Gain=gain,
                         RMS_Reference=reference_rms,
                         Reduction_pct=reduction, Coverage_pct=100 * w.sum() / weights.sum()))
    return rows


def gain_status(lo, hi):
    """Classify the unrounded bounds of an individual-field 95% interval."""
    if not (np.isfinite(lo) and np.isfinite(hi)):
        return "Unavailable"
    if lo > 0:
        return "Significant gain"
    if hi < 0:
        return "Significant loss"
    return "Unresolved"


def bootstrap_gain(paths, rows, root, first_year, years, block_years, resamples, seed, weights,
                   *, target_index=None):
    """Resample whole temporal mean maps independently across the three runs.

    The J7 bootstrap sample is reused in both error calculations. All spatial
    covariance within a block is retained. Intervals are approximate percentile
    bootstrap intervals, conditional on stationary, independent temporal blocks.
    Input layout: root/run/year_02/run_statistics_zonal_<season>.vti, etc.
    """
    if years % block_years or years // block_years < 4:
        raise ValueError("Need at least four complete blocks, with --years divisible by --block-years.")
    from vtkmodules.vtkIOXML import vtkXMLImageDataReader
    names = []
    seasons = set()
    for path in paths:
        run, sep, season = path.stem.partition("_statistics_zonal_")
        if not sep or season not in ("all", "spring", "summer", "fall", "winter"):
            raise ValueError("Block bootstrap requires *_statistics_zonal_<season>.vti input names.")
        names.append(run)
        seasons.add(season)
    if len(seasons) != 1:
        raise ValueError("Use the same season for all three runs.")
    if target_index is None:
        target_index = finest_grid_index([read_means(path) for path in paths])
    target_lat, target_sigma, _ = read_means(paths[target_index])
    datasets = []
    counts_by_year = {}
    ranges_by_year = {}
    for run, pooled_path in zip(names, paths):
        pooled_lat, _, _, pooled_native = read_means(pooled_path, include_native=True)
        yearly = {field: [] for field in FIELDS}
        for year in range(first_year, first_year + years):
            path = root / run / f"year_{year:02d}" / f"{run}_statistics_zonal_{season}.vti"
            lat, sigma, fields, native = read_means(path, include_native=True)
            if native != pooled_native:
                raise ValueError(f"{path}: native diagnostic settings differ from the pooled VTI.")
            if sigma.shape != target_sigma.shape or not np.allclose(sigma, target_sigma):
                raise ValueError(f"{path}: P/Ps grid differs from the comparison grid.")
            if not np.array_equal(lat, pooled_lat):
                raise ValueError(f"{path}: latitude grid differs from its pooled VTI.")
            reader = vtkXMLImageDataReader()
            reader.SetFileName(str(path))
            reader.Update()
            sizes = reader.GetOutput().GetFieldData().GetArray("CIBlockSizes")
            if sizes is None:
                raise ValueError(f"{path}: missing CIBlockSizes.")
            sizes = vtk_to_numpy(sizes).ravel()
            if len(sizes) != 1 or sizes[0] <= 0 or sizes[0] != int(sizes[0]):
                raise ValueError(f"{path}: expected one complete year or season.")
            count = int(sizes[0])
            if counts_by_year.setdefault(year, count) != count:
                raise ValueError(f"{path}: snapshot count differs between runs for year {year}.")
            bounds = reader.GetOutput().GetFieldData().GetArray("SnapshotIndexRange")
            if bounds is not None:
                bounds = tuple(vtk_to_numpy(bounds).ravel())
                if len(bounds) != 2 or bounds[1] - bounds[0] + 1 != sizes[0]:
                    raise ValueError(f"{path}: invalid SnapshotIndexRange.")
                if ranges_by_year.setdefault(year, bounds) != bounds:
                    raise ValueError(f"{path}: snapshot indices differ between runs for year {year}.")
            overlap = band_weights(lat, target_lat) if native is None else None
            for field in FIELDS:
                yearly[field].append(fields[field] if native is not None else coarsen(fields[field], overlap))
        datasets.append({field: np.stack(values) for field, values in yearly.items()})
    counts = np.array([counts_by_year[year] for year in range(first_year, first_year + years)])
    # Season lengths can differ by a snapshot. The pooled climatologies
    # weight snapshots equally, so weight each mean map by its snapshot count.
    for path, annual in zip(paths, datasets):
        lat, _, fields, native = read_means(path, include_native=True)
        overlap = band_weights(lat, target_lat) if native is None else None
        for field in FIELDS:
            pooled = np.average(annual[field], axis=0, weights=counts)
            supplied = fields[field] if native is not None else coarsen(fields[field], overlap)
            if not np.allclose(pooled, supplied, rtol=1e-5, atol=1e-6, equal_nan=True):
                raise ValueError(f"{path}/{field}: pooled annual means do not match supplied climatology; "
                                 "check snapshot ranges and diagnostic definitions.")
    rng = np.random.default_rng(seed)
    nblocks = years // block_years
    grouped_counts = counts.reshape(nblocks, block_years)
    block_counts = grouped_counts.sum(axis=1)
    for row in rows:
        field = row["Field"]
        # Freeze coverage across every year, all runs, and all bootstrap samples.
        a = np.stack([dataset[field] for dataset in datasets])
        valid = np.isfinite(a).all(axis=(0, 1))
        if not valid.any():
            raise ValueError(f"{field}: no common coverage across all annual fields.")
        w = weights[valid] / weights[valid].sum()
        grouped = a[:, :, valid].reshape(3, nblocks, block_years, -1)
        block = (grouped * grouped_counts[None, :, :, None]).sum(axis=2) / block_counts[None, :, None]
        # Subtract the same spatial reference from all blocks to avoid loss
        # of precision when small temperature errors sit on a large Kelvin mean.
        vectors = (block - block[2].mean(axis=0)).reshape(3*nblocks, -1) * np.sqrt(w)
        # Small Gram matrices preserve the exact spatial RMS while avoiding
        # storing thousands of resampled spatial maps.
        gram = vectors @ vectors.T
        def gains(coeff):
            def norm_squared(d):
                return np.maximum(np.einsum("bi,ij,bj->b", d, gram, d, optimize=True), 0)
            d5 = np.concatenate((coeff[:,0], np.zeros_like(coeff[:,1]), -coeff[:,2]), axis=1)
            da = np.concatenate((np.zeros_like(coeff[:,0]), coeff[:,1], -coeff[:,2]), axis=1)
            e5, ea = np.sqrt(norm_squared(d5)), np.sqrt(norm_squared(da))
            return e5-ea
        # Compute the reported point estimates on precisely the same coverage.
        means = np.average(block, axis=1, weights=block_counts)
        e5, ea = [np.sqrt(np.sum(w*(means[i]-means[2])**2)) for i in (0,1)]
        row.update(RMS_Error_Low=e5, RMS_Error_Adaptive=ea, Gain=e5-ea,
                   RMS_Reference=np.sqrt(np.sum(w * means[2]**2)),
                   Reduction_pct=100*(e5-ea)/e5 if e5 > 0 else np.nan,
                   Coverage_pct=100*weights[valid].sum()/weights.sum())
        samples = []
        for start in range(0, resamples, 500):
            count = min(500, resamples-start)
            sampled = rng.multinomial(nblocks, np.full(nblocks, 1/nblocks), size=(count, 3))
            coeff = sampled * block_counts
            coeff = coeff / coeff.sum(axis=-1, keepdims=True)
            samples.append(gains(coeff))
        samples = np.concatenate(samples)
        lo, hi = np.quantile(samples, [.025, .975])
        row.update(Gain_CI95_Low=lo, Gain_CI95_High=hi, GainStatus=gain_status(lo, hi),
                   BootstrapBlocks=nblocks, BlockYears=block_years, Resamples=resamples)


def format_gain_report(rows, weighting, target_run, latitude_count, target_role):
    lines = [
        "Bootstrap intervals apply to individual fields without multiple-comparison adjustment. "
        "They assume stationarity, independent blocks, and independent runs. "
        "A small number of blocks and nonlinear RMS sampling bias limit accuracy.",
        "",
        f"Spatial weighting: {weighting}",
        f"Target latitude grid: {target_run} ({latitude_count} bands, {target_role} run)",
        f"{'Field':22} {'Units':9} {'Low RMS err':>11} {'Adapt RMS err':>13} {'Gain':>11} {'Ref RMS':>11} "
        f"{'Low/Ref %':>10} {'Adapt/Ref %':>11} "
        f"{'95% CI low':>11} {'95% CI high':>11} {'Reduction %':>12}  Status (95%)",
    ]
    row_format = ("{Field:22} {Units:9} {RMS_Error_Low:#11.4g} {RMS_Error_Adaptive:#13.4g} {Gain:#11.4g} "
                  "{RMS_Reference:#11.4g} {Low_Error_pct_of_Ref:10.1f} {Adaptive_Error_pct_of_Ref:11.1f} "
                  "{Gain_CI95_Low:#11.4g} {Gain_CI95_High:#11.4g} "
                  "{Reduction_pct:12.1f}  {GainStatus}")
    lines.extend(row_format.format(**row) for row in rows)
    return "\n".join(lines) + "\n"


def unpack_zonal_archive(path, root):
    """Copy only expected regular VTI entries into the private working directory."""
    pooled = None
    years = []
    run = None
    season = None
    pattern = re.compile(r"([^/]+)/(pooled|year_[0-9]{2,})/([^/]+)")
    with tarfile.open(path, "r:gz") as archive:
        for entry in archive:
            match = pattern.fullmatch(entry.name)
            if not entry.isfile() or match is None:
                raise ValueError(f"{path}: unexpected archive entry {entry.name!r}.")
            name, period, filename = match.groups()
            file_match = re.fullmatch(rf"{re.escape(name)}_statistics_zonal_(all|spring|summer|fall|winter)\.vti",
                                      filename)
            if (name in (".", "..") or "\\" in name or
                    file_match is None):
                raise ValueError(f"{path}: invalid archive entry {entry.name!r}.")
            if run is not None and name != run:
                raise ValueError(f"{path}: archive contains more than one run.")
            run = name
            if season is not None and file_match[1] != season:
                raise ValueError(f"{path}: archive contains more than one season.")
            season = file_match[1]
            target = root / name / period / filename
            target.parent.mkdir(parents=True, exist_ok=True)
            with archive.extractfile(entry) as source, target.open("xb") as destination:
                shutil.copyfileobj(source, destination)
            if period == "pooled":
                pooled = target
            else:
                year = int(period.removeprefix("year_"))
                if year < 1 or period != f"year_{year:02d}":
                    raise ValueError(f"{path}: invalid annual directory {period}.")
                years.append(year)
    years.sort()
    if pooled is None or not years or any(b != a + 1 for a, b in zip(years, years[1:])):
        raise ValueError(f"{path}: expected pooled statistics and consecutive annual years.")
    return pooled, years


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for role in ("low", "adaptive", "reference"):
        parser.add_argument(role, type=Path,
                            help=f"{role} run's pooled VTI or .tar.gz archive")
    parser.add_argument("--output", type=Path, default=Path("zonal_climate_comparison.csv"),
                        help="CSV output path; also writes a plain-text table beside it")
    parser.add_argument("--no-plots", action="store_true", help=argparse.SUPPRESS)
    parser.add_argument("--annual-means-dir", "--annual-root", dest="annual_root", type=Path,
                        help="read year or season mean VTIs from DIR/RUN/year_NN to compute gain intervals")
    parser.add_argument("--first-model-year", type=int, help="defaults to archive metadata or model year 2")
    parser.add_argument("--years", type=int, help="defaults to archive coverage or 10 retained years")
    parser.add_argument("--block-years", type=int, choices=[1,2], default=1)
    parser.add_argument("--resamples", type=int, default=10000)
    parser.add_argument("--seed", type=int, default=12345)
    parser.add_argument("--weighting", choices=("mass", "sigma"), default="mass",
                        help="mass uses fixed reference surface pressure (default); sigma uses area times P/Ps thickness")
    parser.add_argument("--reference-pressure-vti", type=Path,
                        help="optional matching reference zonal VTI containing ZonalSurfacePressure or projected Ps")
    parser.add_argument("--target-grid", choices=("auto", "low", "reference", "j5", "j7"), default="auto",
                        help="default: finest input grid, preferring the reference in a tie; "
                             "j5 and j7 are aliases for low and reference")
    args = parser.parse_args()
    if ((args.years is not None and args.years < 4) or args.resamples < 1000 or
            (args.first_model_year is not None and args.first_model_year < 1)):
        parser.error("Need at least four years, 1000 resamples, and a positive first model year.")
    inputs = [args.low, args.adaptive, args.reference]
    archive_inputs = [p.name.endswith(".tar.gz") for p in inputs]
    archive_mode = all(archive_inputs)
    if not ((archive_mode and args.annual_root is None) or
            (not any(archive_inputs) and args.annual_root is not None)):
        parser.error("Gain confidence intervals require three zonal archives, or three pooled VTIs "
                     "with --annual-means-dir pointing to the block means.")
    report_path = args.output.with_suffix(".txt")
    if report_path == args.output:
        report_path = args.output.with_suffix(".table.txt")
    output_paths = {args.output.resolve(), report_path.resolve()}
    if len(output_paths) != 2:
        parser.error("The CSV and text report paths must differ.")
    if output_paths.intersection(p.resolve() for p in inputs):
        parser.error("Output path matches an input.")
    if args.reference_pressure_vti is not None:
        if args.weighting != "mass":
            parser.error("--reference-pressure-vti requires mass weighting.")
        if args.reference_pressure_vti.resolve() in output_paths:
            parser.error("Output path matches the reference pressure VTI.")
    try:
        with TemporaryDirectory(prefix="wavetrisk-diagnosis-") if archive_mode else nullcontext() as staging:
            paths, root = inputs, args.annual_root
            first_year = args.first_model_year if args.first_model_year is not None else 2
            years = args.years if args.years is not None else 10
            if archive_mode:
                root = Path(staging)
                unpacked = [unpack_zonal_archive(path, root) for path in inputs]
                paths, retained = zip(*unpacked)
                labels = retained[0]
                if any(selection != labels for selection in retained[1:]):
                    raise ValueError("Archives must cover the same retained model years.")
                first_year, years = labels[0], len(labels)
                if args.first_model_year not in (None, first_year) or args.years not in (None, years):
                    raise ValueError("Explicit year options must match the full period of the archives.")
            seasons = {p.stem.split("_statistics_zonal_")[-1] for p in paths if "_statistics_zonal_" in p.stem}
            if len(seasons) > 1:
                raise ValueError("Season suffixes differ. Supply three files from the same season.")
            if args.target_grid == "auto":
                grids = [read_means(path) for path in paths]
                target_index = finest_grid_index(grids)
                lat, sigma, _ = grids[target_index]
            else:
                target_index = 0 if args.target_grid in ("low", "j5") else 2
                lat, sigma, _ = read_means(paths[target_index])
            target_role = ("low", "adaptive", "reference")[target_index]
            target_run = paths[target_index].stem.partition("_statistics_zonal_")[0]
            native = read_means(paths[target_index], include_native=True)[3] is not None
            if args.weighting == "mass":
                weights = fixed_reference_weights(lat, sigma, args.reference_pressure_vti or paths[2],
                                                  allow_projected_ps=args.reference_pressure_vti is not None)
            else:
                weights = spatial_weights(lat, sigma)
            rows = compare(paths, weights=weights, target_index=target_index)
            bootstrap_gain(paths, rows, root, first_year, years,
                           args.block_years, args.resamples, args.seed, weights,
                           target_index=target_index)
            for row in rows:
                reference_rms = row["RMS_Reference"]
                scale = 100 / reference_rms if reference_rms > 0 else np.nan
                row["Low_Error_pct_of_Ref"] = row["RMS_Error_Low"] * scale
                row["Adaptive_Error_pct_of_Ref"] = row["RMS_Error_Adaptive"] * scale
                row["Weighting"] = args.weighting
                row["TargetGrid"] = target_run
                row["TargetGridRole"] = target_role
                if native:
                    row["ZonalMethod"] = "native_spherical_rings"
        with args.output.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
        report = format_gain_report(rows, args.weighting, target_run, lat.size, target_role)
        if native:
            report = "Zonal statistics: native spherical latitude rings\n\n" + report
        report_path.write_text(report, encoding="utf-8")
    except (ValueError, OSError, EOFError, tarfile.TarError) as exc:
        parser.error(str(exc))
    print(report, end="")
    print(f"Saved {args.output}")
    print(f"Saved {report_path}")
    settings = dict(method="percentile bootstrap of independent whole temporal fields",
                    annual_root=str(args.annual_root.resolve()) if args.annual_root else None,
                    paths=[str(p.resolve()) for p in inputs],
                    first_model_year=first_year, years=years,
                    block_years=args.block_years, resamples=args.resamples, seed=args.seed,
                    confidence_level=.95, independent_runs=True, weighting=args.weighting,
                    target_grid=args.target_grid, target_grid_run=target_run,
                    target_grid_role=target_role, target_grid_latitudes=int(lat.size),
                    zonal_method="native_spherical_rings" if native else "sampled_longitude_latitude",
                    reference_pressure_vti=(str(args.reference_pressure_vti.resolve())
                                            if args.reference_pressure_vti is not None else None))
    args.output.with_suffix(".bootstrap.json").write_text(json.dumps(settings, indent=2)+"\n")


if __name__ == "__main__":
    main()
