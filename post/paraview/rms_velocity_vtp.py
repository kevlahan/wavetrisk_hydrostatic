#!/usr/bin/env python3
"""Area-weighted RMS velocity on a triangular longitude-latitude VTP mesh.

Dependencies: numpy, vtk (e.g. conda install numpy vtk).
Coordinates must be x=longitude and y=latitude in degrees. Velocities must
be scalar CellData arrays named Velocity_Zonal and Velocity_Meridional;
Velocity_Vertical is required only with --include-vertical.

Examples:
    python rms_velocity_vtp.py snapshot.vtp
    python rms_velocity_vtp.py snapshot.vtp --lat-min 20 --lat-max 60
    python rms_velocity_vtp.py snapshot.vtp --lon-min -80 --lon-max -30
    python rms_velocity_vtp.py snapshot.vtp --lon-min 170 --lon-max -170
    python rms_velocity_vtp.py snapshot.vtp --include-vertical

For cell i with spherical area A_i, the default result is
    sqrt(sum_i A_i * (u_i**2 + v_i**2) / sum_i A_i).
This includes the mean flow; no mean velocity is subtracted.

Areas are computed from spherical triangles, not planar longitude-latitude
areas. The sphere radius cancels from the RMS, so unit-sphere areas are used.
Latitude/longitude limits select complete cells by their spherical centroids;
cells crossing a limit are not clipped. The resulting region edge therefore
has an uncertainty of about one mesh cell. All longitudes are included by
default. Longitude bounds run eastward from --lon-min to --lon-max and accept
either -180..180 or 0..360 notation. For example, 170 to -170 selects the
20-degree region crossing the date line; 350 to 10 crosses Greenwich.
Bounds separated by exactly 360 degrees select all longitudes. Equal bounds
or bounds more than 360 degrees apart are rejected.
All cells are included by default, including penalized cells. The optional
--penalization-max keeps cells with Penalization <= the given threshold.
No density, layer-thickness or volume weighting is applied.
"""

import argparse
from pathlib import Path

import numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy


def spherical_geometry(lonlat, triangles):
    """Return unit-sphere areas and centroid latitude/longitude in degrees."""
    lon, lat = np.deg2rad(lonlat[:, :2]).T
    xyz = np.column_stack((np.cos(lat) * np.cos(lon),
                           np.cos(lat) * np.sin(lon), np.sin(lat)))
    a, b, c = (xyz[triangles[:, j]] for j in range(3))
    dot = lambda x, y: np.einsum("ij,ij->i", x, y)
    # Spherical excess: robust for small cells, poles and the longitude seam.
    numerator = np.abs(dot(a, np.cross(b, c)))
    denominator = 1.0 + dot(a, b) + dot(b, c) + dot(c, a)
    area = 2.0 * np.arctan2(numerator, denominator)
    centre = a + b + c
    latitude = np.rad2deg(np.arctan2(centre[:, 2],
                                     np.hypot(centre[:, 0], centre[:, 1])))
    longitude = np.rad2deg(np.arctan2(centre[:, 1], centre[:, 0]))
    return area, latitude, longitude


def compute_rms_velocity(filename, lat_min=-90.0, lat_max=90.0,
                         include_vertical=False, penalization_max=None,
                         lon_min=-180.0, lon_max=180.0):
    """Read a VTP and return RMS components/speed and selected-area diagnostics.

    Speeds have the input velocity units (m/s for the attached WAVETRISK file).
    A common finite-value mask is used for all requested velocity components.
    Longitude bounds define an eastward interval; 170 to -170 crosses the
    date line. The default -180 to 180 includes all longitudes.
    """
    if not (-90.0 <= lat_min < lat_max <= 90.0):
        raise ValueError("Require -90 <= lat_min < lat_max <= 90 degrees.")
    lon_width = lon_max - lon_min
    if (not np.isfinite(lon_min) or not np.isfinite(lon_max)
            or not (0.0 < abs(lon_width) <= 360.0)):
        raise ValueError("Longitude bounds must be finite, different, and at most 360 degrees apart.")
    path = Path(filename).expanduser()
    if not path.is_file():
        raise FileNotFoundError(path)
    reader = vtk.vtkXMLPolyDataReader()
    reader.SetFileName(str(path))
    reader.Update()
    mesh = reader.GetOutput()
    if reader.GetErrorCode() or mesh.GetNumberOfCells() == 0:
        raise ValueError(f"Could not read a nonempty VTP mesh: {path}")
    if (mesh.GetNumberOfVerts() or mesh.GetNumberOfLines()
            or mesh.GetNumberOfStrips()):
        raise ValueError("Expected only triangular polygon cells.")
    polys = mesh.GetPolys()
    offsets = vtk_to_numpy(polys.GetOffsetsArray())
    if not np.all(np.diff(offsets) == 3):
        raise ValueError("Every polygon must be a triangle.")
    triangles = vtk_to_numpy(polys.GetConnectivityArray()).reshape(-1, 3)
    points = vtk_to_numpy(mesh.GetPoints().GetData())
    if not np.all(np.isfinite(points[:, :2])) or np.any(abs(points[:, 1]) > 90):
        raise ValueError("Expected finite longitude/latitude coordinates in degrees.")
    area, latitude, longitude = spherical_geometry(points, triangles)

    def cell_array(name):
        array = mesh.GetCellData().GetArray(name)
        if array is None:
            raise ValueError(f"Missing CellData array: {name}")
        if array.GetNumberOfComponents() != 1:
            raise ValueError(f"Expected scalar CellData array: {name}")
        values = vtk_to_numpy(array).astype(np.float64)
        if len(values) != len(area):
            raise ValueError(f"Cell count mismatch for {name}")
        return values

    names = ["Velocity_Zonal", "Velocity_Meridional"]
    if include_vertical:
        names.append("Velocity_Vertical")
    velocity = np.column_stack([cell_array(name) for name in names])
    selected = ((latitude >= lat_min) & (latitude <= lat_max)
                & np.isfinite(area) & (area > 0))
    if abs(lon_width) != 360.0:
        selected &= ((longitude - lon_min) % 360.0) <= (lon_width % 360.0)
    if penalization_max is not None:
        if not np.isfinite(penalization_max):
            raise ValueError("penalization_max must be finite.")
        penalization = cell_array("Penalization")
        selected &= np.isfinite(penalization) & (penalization <= penalization_max)
    # Ignore VTK duplicate/hidden cells if a ghost array is present.
    ghosts = mesh.GetCellData().GetArray("vtkGhostType")
    if ghosts is not None:
        flags = vtk_to_numpy(ghosts)
        excluded = vtk.vtkDataSetAttributes.DUPLICATECELL | vtk.vtkDataSetAttributes.HIDDENCELL
        selected &= (flags & excluded) == 0
    finite = np.all(np.isfinite(velocity), axis=1)
    skipped = int(np.count_nonzero(selected & ~finite))
    selected &= finite
    if not np.any(selected):
        raise ValueError("No valid cells within the requested selection.")

    weights = area[selected]
    total_area = float(np.sum(weights))
    component_mse = np.sum(weights[:, None] * velocity[selected] ** 2,
                           axis=0) / total_area
    result = {
        "rms_zonal": float(np.sqrt(component_mse[0])),
        "rms_meridional": float(np.sqrt(component_mse[1])),
        "rms_horizontal": float(np.sqrt(np.sum(component_mse[:2]))),
        "n_cells": int(np.count_nonzero(selected)),
        "skipped_nonfinite": skipped,
        "area_steradians": total_area,
        "sphere_area_fraction": total_area / (4.0 * np.pi),
    }
    if include_vertical:
        result["rms_vertical"] = float(np.sqrt(component_mse[2]))
        result["rms_3d"] = float(np.sqrt(np.sum(component_mse)))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("filename", help="Input longitude-latitude .vtp file")
    parser.add_argument("--lat-min", type=float, default=-90.0,
                        help="Southern latitude limit in degrees (default: -90)")
    parser.add_argument("--lat-max", type=float, default=90.0,
                        help="Northern latitude limit in degrees (default: 90)")
    parser.add_argument("--lon-min", type=float, default=-180.0,
                        help="Western/start longitude in degrees (default: -180)")
    parser.add_argument("--lon-max", type=float, default=180.0,
                        help="Eastern/end longitude, eastward from lon-min (default: 180)")
    parser.add_argument("--include-vertical", action="store_true",
                        help="Also compute vertical RMS and 3-D RMS speed")
    parser.add_argument("--penalization-max", type=float,
                        help="Keep cells with Penalization <= this value (default: all)")
    args = parser.parse_args()
    try:
        result = compute_rms_velocity(args.filename, args.lat_min, args.lat_max,
                                      args.include_vertical, args.penalization_max,
                                      lon_min=args.lon_min, lon_max=args.lon_max)
    except (ValueError, OSError) as error:
        parser.error(str(error))
    print(f"Latitude band: {args.lat_min:g} to {args.lat_max:g} degrees (cell centres)")
    print(f"Longitude range: {args.lon_min:g} to {args.lon_max:g} degrees eastward (cell centres)")
    print(f"Selected cells: {result['n_cells']:,}")
    print(f"Selected area / full sphere: {result['sphere_area_fraction']:.10g}")
    print("RMS velocities (input units; m/s for WAVETRISK):")
    for name in ("rms_zonal", "rms_meridional", "rms_horizontal", "rms_vertical", "rms_3d"):
        if name in result:
            print(f"  {name:18s} = {result[name]:.10g}")
    if result["skipped_nonfinite"]:
        print(f"Skipped cells with nonfinite velocity: {result['skipped_nonfinite']}")


if __name__ == "__main__":
    main()
