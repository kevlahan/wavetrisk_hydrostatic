#!/usr/bin/env python3
"""Plot pooled zonal statistics from a VTI or a WAVETRISK statistics archive.

Requires NumPy, Matplotlib, and VTK. Edit the settings below or run with --help.
"""
import argparse
import math
import shutil
import sys
import tarfile
from contextlib import ExitStack
from pathlib import Path, PurePosixPath
from tempfile import TemporaryDirectory

import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOXML import vtkXMLImageDataReader

# Editable defaults. INPUT_DIR contains pooled VTIs or statistics archives.
RUN = "SimpleJ7Z30"
SEASON = "summer"
INPUT_DIR = Path(".")
OUTPUT_DIR = Path(".")
DPI = 160
SHOW_FIGURES = False
LATITUDE_LIMITS = (-90, 90)
PRESSURE_LIMITS = (1, 0)  # Surface at the bottom, top of atmosphere at the top.
MEAN_CMAP = "jet"
SPREAD_CMAP = "viridis"
N_CONTOUR_BANDS = 32

# Panel order, colorbar label, mean color limits, and colorbar tick step.
# These match the ParaView reference. Summer has a different variance scale.
FIELDS = (
    ("Temperature", "Temperature [K]", (140, 340), 20),
    ("Velocity_Zonal", r"Zonal velocity [m s$^{-1}$]", (-40, 40), 5),
    ("EddyKineticEnergy", r"Eddy Kinetic Energy [m$^2$ s$^{-2}$]", (-600, 600), 100),
    ("EddyHeatFlux", r"Eddy Heat Flux [K m s$^{-1}$]", (-40, 40), 5),
    ("TemperatureVariance", r"Eddy temperature variance [K$^2$]", (-80, 80), 100),
    ("EddyMomentumFlux", r"Eddy Momentum Flux [m$^2$ s$^{-2}$]", (-100, 100), 20),
)
MEAN_SCALE_OVERRIDES = {"fall": {"TemperatureVariance": ((-40, 40), 10)}}

# Layout is one six-panel figure per statistic. For fixed spread scales across
# runs, add a maximum keyed by (suffix, field), e.g. ("_TimeStdDev", "Temperature"): 10.
SPREAD_MAX_OVERRIDES = {}
STATISTICS = (
    ("", "mean", "Climatological mean"),
    ("_TimeStdDev", "stddev", "Temporal standard deviation"),
    ("_CI95HalfWidth", "ci95_half_width", "95% confidence half-width of the mean"),
)


FIELD_UNITS = {
    "Temperature": "K",
    "Velocity_Zonal": "m/s",
    "EddyKineticEnergy": "m^2/s^2",
    "EddyHeatFlux": "K m/s",
    "TemperatureVariance": "K^2",
    "EddyMomentumFlux": "m^2/s^2",
}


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
                         "or --weighting sigma. You can also supply "
                         "a matching --reference-pressure-vti.")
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
    for name, unit in FIELD_UNITS.items():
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
    native = image.GetFieldData().GetArray("NativeRingDiagnosticsVersion")
    if native is not None:
        expected = -90 + (np.arange(ny) + 0.5) * (180 / ny)
        valid_lat = (native.GetNumberOfValues() == 1 and native.GetTuple1(0) == 1
                     and np.allclose(source_lat, expected, rtol=0, atol=1e-6))
    else:
        valid_lat = np.all(np.diff(source_lat) > 0) and np.allclose(source_lat[[0, -1]], [-90, 90])
    if not valid_lat:
        raise ValueError(f"{pressure_path}: invalid global latitude grid for reference pressure.")
    if nz > 1 and spacing[2] <= 0:
        raise ValueError(f"{pressure_path}: reference levels must increase from top to bottom.")
    profile = surface_pressure_profile(image, pressure_path, allow_projected_ps=allow_projected_ps)
    reference_pressure = band_weights(source_lat, lat) @ profile
    return spatial_weights(lat, sigma, reference_pressure)


def input_path(explicit_path, directory, run, season):
    if explicit_path is not None:
        if not explicit_path.is_file():
            raise FileNotFoundError(f"Input file not found: {explicit_path}")
        return explicit_path
    choices = (season, "all") if season == "summer" else (season,)
    for label in choices:
        for suffix in (".vti", ".tar.gz", ".tgz"):
            path = directory / f"{run}_statistics_zonal_{label}{suffix}"
            if path.is_file():
                if label != season:
                    print(f"No {season} statistics found. Using {path.name}.")
                return path
    raise FileNotFoundError(f"No pooled VTI or statistics archive for {run}, season {season}, in {directory}.")


def pooled_vti_path(path, stack):
    """Stage only RUN/pooled/RUN_statistics_zonal_SEASON.vti from an archive."""
    if not path.name.endswith((".tar.gz", ".tgz")):
        return path
    temporary = Path(stack.enter_context(TemporaryDirectory(prefix="wavetrisk-plot-")))
    pooled = None
    with tarfile.open(path, "r|gz") as archive:
        for member in archive:
            parts = PurePosixPath(member.name).parts
            if len(parts) != 3 or parts[1] != "pooled" or parts[0] in ("/", ".."):
                continue
            run, _, name = parts
            expected = {f"{run}_statistics_zonal_{season}.vti" for season in
                        ("all", "spring", "summer", "fall", "winter")}
            if name not in expected:
                continue
            if pooled is not None or not member.isfile():
                raise ValueError(f"{path}: expected exactly one regular pooled statistics VTI.")
            pooled = temporary / name
            with archive.extractfile(member) as source, pooled.open("wb") as destination:
                shutil.copyfileobj(source, destination)
    if pooled is None:
        raise ValueError(f"{path}: no pooled zonal VTI found. Use a statistics archive from lonlat_to_3D.py.")
    return pooled


def read_zonal_vti(path):
    reader = vtkXMLImageDataReader()
    if not reader.CanReadFile(str(path)):
        raise ValueError(f"Cannot read VTI file: {path}")
    reader.SetFileName(str(path))
    reader.Update()
    image = reader.GetOutput()
    nx, nlat, nz = image.GetDimensions()
    if reader.GetErrorCode() or nx != 1 or nlat < 2 or nz < 2:
        raise ValueError(f"{path.name} must have zonal VTI dimensions (1, nlat, nz).")

    origin = image.GetOrigin()
    spacing = image.GetSpacing()
    extent = image.GetExtent()
    lat = origin[1] + spacing[1] * (extent[2] + np.arange(nlat))
    pressure = origin[2] + spacing[2] * (extent[4] + np.arange(nz))

    point_data = image.GetPointData()
    names = [field + suffix for field, _, _, _ in FIELDS for suffix, _, _ in STATISTICS]
    arrays = {}
    for name in names:
        vtk_array = point_data.GetArray(name)
        if vtk_array is None:
            continue
        if vtk_array.GetNumberOfComponents() != 1:
            raise ValueError(f"Expected a scalar field for {name!r}.")
        # VTK stores x fastest. With nx=1, latitude varies fastest.
        arrays[name] = vtk_to_numpy(vtk_array).reshape(nz, nlat).copy()
    if not arrays:
        raise ValueError(f"{path.name} contains none of the expected zonal statistics arrays.")
    has_surface_pressure = image.GetFieldData().GetArray("ZonalSurfacePressure") is not None
    return lat, pressure, arrays, has_surface_pressure


def rounded_maximum(value):
    """Round up to a readable scale, keeping sub-unit fields on a decimal scale."""
    if value <= 0:
        return 1
    step = 10.0 ** (math.floor(math.log10(value)) - 1)
    if value >= 1:
        step = max(1, step)
    return math.ceil(value / step) * step


def make_figure(lat, pressure, arrays, season, suffix):
    fig, axes = plt.subplots(2, 3, figsize=(17, 7.7), layout="constrained")

    for ax, (field, label, limits, tick_step) in zip(axes.flat, FIELDS):
        name = field + suffix
        values = arrays.get(name)
        ax.set(xlabel=r"Latitude [$^\circ$]", ylabel=r"$P/P_s$")
        ax.yaxis.label.set_rotation(0)
        ax.yaxis.label.set_horizontalalignment("right")
        ax.set_xticks(np.arange(-90, 91, 30))
        ax.set_yticks(np.linspace(0, 1, 5), ["0", "0.25", "0.5", "0.75", "1"])
        ax.set(xlim=LATITUDE_LIMITS, ylim=PRESSURE_LIMITS)
        finite = values[np.isfinite(values)] if values is not None else np.array([])
        if not finite.size:
            message = "Array missing from VTI" if values is None else "No finite values"
            ax.text(0.5, 0.5, f"{field}\n{message}", ha="center", va="center", transform=ax.transAxes)
            continue

        if suffix:
            maximum = SPREAD_MAX_OVERRIDES.get((suffix, field), rounded_maximum(float(finite.max())))
            lo, hi = 0, maximum
            ticks = np.linspace(lo, hi, 6)
            cmap = SPREAD_CMAP
        else:
            (lo, hi), tick_step = MEAN_SCALE_OVERRIDES.get(season, {}).get(
                field, (limits, tick_step))
            ticks = np.arange(lo, hi + 0.5 * tick_step, tick_step)
            cmap = MEAN_CMAP

        # Saturate values outside the display range, as in the ParaView panels.
        levels = np.linspace(lo, hi, N_CONTOUR_BANDS + 1)
        display_values = np.clip(np.ma.masked_invalid(values), lo, hi)
        contours = ax.contourf(lat, pressure, display_values, levels=levels, cmap=cmap)
        colorbar = fig.colorbar(contours, ax=ax, ticks=ticks, pad=0.025, fraction=0.05,
                               format=FormatStrFormatter("%g"))
        colorbar.set_label(label)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, nargs="?", help="pooled VTI or .tgz/.tar.gz statistics archive")
    parser.add_argument("--run", default=RUN, help="run prefix")
    parser.add_argument("--season", default=SEASON, choices=("spring", "summer", "fall", "winter", "all"))
    parser.add_argument("--input-dir", type=Path, default=INPUT_DIR)
    parser.add_argument("--output-dir", type=Path, default=OUTPUT_DIR)
    parser.add_argument("--show", action="store_true", default=SHOW_FIGURES)
    parser.add_argument("--compare", type=Path, action="append", default=[],
                        help="add a pooled VTI or archive on the same grid and use common valid coverage")
    parser.add_argument("--weighting", choices=("mass", "sigma"),
                        help="default: mass when surface pressure is available, sigma for older VTIs without it")
    parser.add_argument("--reference-pressure-vti", type=Path,
                        help="use this reference surface pressure instead of the primary VTI's")
    parser.add_argument("--table-only", action="store_true", help="skip figure generation")
    args = parser.parse_args()
    if args.reference_pressure_vti is not None and args.weighting == "sigma":
        parser.error("--reference-pressure-vti requires mass weighting.")

    try:
        path = input_path(args.input, args.input_dir, args.run, args.season)
        with ExitStack() as stack:
            pooled = pooled_vti_path(path, stack)
            pooled_stem = pooled.stem
            lat, pressure, arrays, has_surface_pressure = read_zonal_vti(pooled)
            datasets = [(str(path), arrays)]
            for other in args.compare:
                other_lat, other_pressure, other_arrays, _ = read_zonal_vti(pooled_vti_path(other, stack))
                if (other_lat.shape != lat.shape or other_pressure.shape != pressure.shape
                        or not np.allclose(other_lat, lat) or not np.allclose(other_pressure, pressure)):
                    raise ValueError(f"{other}: comparison VTIs must use the same latitude and P/Ps grid.")
                datasets.append((str(other), other_arrays))
            weighting = args.weighting
            if weighting is None:
                weighting = "mass" if has_surface_pressure or args.reference_pressure_vti else "sigma"
                if weighting == "sigma":
                    print(f"{path.name} has no zonal surface pressure; the report uses sigma weighting.",
                          file=sys.stderr)
            if weighting == "mass":
                weights = fixed_reference_weights(lat, pressure, args.reference_pressure_vti or pooled,
                                                  allow_projected_ps=args.reference_pressure_vti is not None)
            else:
                weights = spatial_weights(lat, pressure)
    except (OSError, EOFError, ValueError, tarfile.TarError) as error:
        parser.error(str(error))

    prefix, separator, season = pooled_stem.rpartition("_statistics_zonal_")
    if not separator:
        prefix, season = pooled_stem, args.season
    args.output_dir.mkdir(parents=True, exist_ok=True)
    tag = "convergence_comparison" if args.compare else "convergence"
    report_path = args.output_dir / f"{prefix}_climatology_{season}_{tag}.txt"
    write_convergence_report(report_path, convergence_rows(datasets, weights, weighting))
    print(report_path)
    if args.table_only:
        return
    for suffix, tag, title in STATISTICS:
        expected = [field + suffix for field, _, _, _ in FIELDS]
        missing = [name for name in expected if name not in arrays]
        if len(missing) == len(expected):
            print(f"Skipping {title.lower()}: no matching arrays in {path.name}.", file=sys.stderr)
            continue
        if missing:
            print(f"{path.name} is missing: {', '.join(missing)}.", file=sys.stderr)
        fig = make_figure(lat, pressure, arrays, season, suffix)
        output = args.output_dir / f"{prefix}_climatology_{season}_{tag}.png"
        fig.savefig(output, dpi=DPI)
        print(output)
        if not args.show:
            plt.close(fig)
    if args.show:
        plt.show()


if __name__ == "__main__":
    main()
