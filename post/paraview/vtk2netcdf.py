#!/usr/bin/env python3
"""Convert WAVETRISK VTK exports to NetCDF with CF metadata.

Usage: python vtk2netcdf.py run t1 [t2] [--grid lonlat|native] [options]

  run, t1, t2      exports <run>_<tttt>_tri.vtp (or _hex.vtu with --hex) numbered t1 to t2 (t2 = t1 if left out)
  --grid lonlat    (default) uniform longitude-latitude grid, all the exports in one file, <run>_lonlat.nc
  --grid native    the adaptive grid itself, one file per export, <run>_<tttt>_native.nc

Examples:
  python vtk2netcdf.py SimpleJ5J7Z30 1 73                           # one file, resolution of the finest level
  python vtk2netcdf.py SimpleJ5J7Z30 1 73 --resolution 1 --fields Temperature,Velocity_Zonal
  python vtk2netcdf.py drakeJ6J8Z60 6 --grid native --layers 60     # surface layer, cell values unchanged

Longitude-latitude grid. The value of a longitude-latitude cell is the mean of the export's cells over it, weighted by
the areas of overlap. The areas are exact: the sides of the export's cells are great circles, those of the output cells
are meridians and parallels (overlap_areas). So for each field and layer the sum over the sphere of area x value is the
same as on the export's grid, to the single precision of the values, and a constant stays constant. Nothing is
interpolated. Zonal and meridional velocity are averaged as two scalars, like the other fields.

Land. Incompressible (ocean) runs mark land by the penalization mask, 0 in the sea and 1 on land, with values between
at the coast. The sea fraction of a cell is 1 - mask, and means are taken over the sea only (weights area x sea
fraction). The file holds the fraction (sea_fraction); cells where it is below --min-sea-fraction are missing. The
sum of cell_area x sea_fraction x value is conserved, but for the sea in the cells set to missing. --keep-land ignores
the mask. The hexagon export does not hold the mask.

Uses netCDF4 if it is installed (NetCDF-4, compressed), else scipy (NetCDF-3, not compressed, and the whole output file
is held in memory until it is written). Exports of earlier versions (.vtk.tgz) are also read; they hold no time, which
is taken from <run>_saves.txt (save_index.py) or from --step-days.
"""
import argparse
import os
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from vtkmodules.util.numpy_support import vtk_to_numpy

sys.path.insert(0, str(Path(__file__).resolve().parent))
from save_index import export_time, read_index  # noqa: E402
from wt_vtk import Export, export_path, old_archive_path, old_layer_name  # noqa: E402

FILL = np.float32(9.969209968386869e36)   # NetCDF's default missing value for real(4)
POLE = 1e-7                               # distance from the axis, in radii, below which a vertex is a pole (real(4) data)

# Name in the export: (name in the file, units, standard name, long name) for compressible and incompressible runs.
# The standard name is None where the CF table has none for the quantity stored
ATMOSPHERE = {
    "Level": ("Level", "1", None, "finest active grid level"),
    "Topography": ("Topography", "m", "surface_altitude", "topography height"),
    "Ps": ("Ps", "Pa", "surface_air_pressure", "surface pressure"),
    "Temperature": ("Temperature", "K", "air_temperature", "temperature at the layer's mid pressure"),
    "Velocity_Zonal": ("Velocity_Zonal", "m s-1", "eastward_wind", "zonal velocity"),
    "Velocity_Meridional": ("Velocity_Meridional", "m s-1", "northward_wind", "meridional velocity"),
    "OMEGA": ("OMEGA", "Pa s-1", "lagrangian_tendency_of_air_pressure", "vertical velocity in pressure coordinates"),
    "Vorticity": ("Vorticity", "s-1", "atmosphere_upward_relative_vorticity", "relative vorticity"),
    "Geopot_Height": ("Geopot_Height", "m", "geopotential_height", "geopotential height of the layer"),
    "Pressure": ("Pressure", "Pa", "air_pressure", "pressure at the middle of the layer"),
    "P/Ps": ("P_over_Ps", "1", None, "pressure at the middle of the layer divided by the surface pressure"),
    "dz": ("dz", "m", None, "mass of the layer per unit area divided by the reference density (not a geometric thickness)"),
    "Surface": ("Surface_Temperature", "K", "surface_temperature", "surface temperature"),
}
OCEAN = {
    "Level": ATMOSPHERE["Level"],
    "Topography": ("Topography", "m", None, "height of the sea floor above mean sea level (negative)"),
    "Eta": ("Eta", "m", "sea_surface_height_above_mean_sea_level", "free surface height"),
    "Density": ("Density", "kg m-3", "sea_water_density", "density"),
    "Velocity_Zonal": ("Velocity_Zonal", "m s-1", "eastward_sea_water_velocity", "zonal velocity"),
    "Velocity_Meridional": ("Velocity_Meridional", "m s-1", "northward_sea_water_velocity", "meridional velocity"),
    "Velocity_Vertical": ("Velocity_Vertical", "m s-1", "upward_sea_water_velocity", "vertical velocity"),
    "Vorticity": ("Vorticity", "s-1", "ocean_relative_vorticity", "relative vorticity"),
    "Geopot_Height": ("Geopot_Height", "m", "height_above_mean_sea_level",
                      "height of the middle of the layer (negative below mean sea level)"),
    "P/Ps": ("P_over_Ps", "1", None, "pressure at the middle of the layer divided by the bottom pressure"),
    "dz": ("dz", "m", None, "thickness of the layer times the porosity (the thickness where there is no land)"),
    "Surface": ("Surface_Density", "kg m-3", None, "surface density"),
}
ONCE = ("Level", "Topography", "Ps", "Eta")          # fields that do not depend on the layer


# ---- Geometry on the unit sphere ------------------------------------------------------------------------------------
def polygon_areas(xyz):
    """Areas of the spherical polygons xyz (n, vertices, 3), counterclockwise from outside; vertices may be repeated"""
    a = xyz[:, 0]
    area = np.zeros(len(xyz))
    for i in range(1, xyz.shape[1] - 1):   # triangles of a fan (Van Oosterom and Strackee 1983)
        b, c = xyz[:, i], xyz[:, i + 1]
        det = np.einsum("ij,ij->i", a, np.cross(b - a, c - a))
        area += 2 * np.arctan2(det, 1 + np.einsum("ij,ij->i", a, b) + np.einsum("ij,ij->i", b, c) + np.einsum("ij,ij->i", c, a))
    return area


def tan_lat(t1, c, u):
    """tan(latitude) at longitude u from the start of a great circle that has tan(latitude) = t1 cos u + c sin u"""
    return t1 * np.cos(u) + c * np.sin(u)


def area_to_equator(ta, tb, du):
    """Integral of sin(latitude) over the longitudes du of a great circle from tan(latitude) ta to tb"""
    ha, hb = ta / (1 + np.hypot(1, ta)), tb / (1 + np.hypot(1, tb))   # tan(latitude/2)
    return 2 * np.arctan(np.tan(du / 2) * (ha + hb) / (1 + ha * hb))


def expand(count):
    """For item i repeated count[i] times: the items, and the number 0 ... count[i]-1 of each repeat"""
    item = np.repeat(np.arange(len(count)), count)
    return item, np.arange(len(item)) - np.repeat(np.cumsum(count) - count, count)


def overlap_areas(xyz, nlon, nlat):
    """Areas common to each cell of the uniform longitude-latitude grid (rows, latitude by latitude from the south pole,
    longitude from -180) and each spherical polygon (columns), on the unit sphere, as a sparse matrix.

    Exact: by Green's theorem the area of a polygon in a latitude-longitude cell is minus the sum over the polygon's
    sides of the integral of (z clipped to the cell - z of the cell's south side) d(longitude), z = sin(latitude), and
    the integral of z along a great circle has a closed form (area_to_equator). The sides are cut where they are
    furthest from the equator and at the meridians and parallels of the grid. A pole is a side of the
    (longitude, z) map: polygons that contain one or have it as a vertex get the missing piece of the side z = 1.
    """
    total = csr_matrix((nlon * nlat, len(xyz)))
    chunk = 100000
    parts = [_overlap(xyz[i:i + chunk], i, len(xyz), nlon, nlat) for i in range(0, len(xyz), chunk)]
    for part in parts:
        total = total + part
    return total


def _overlap(xyz, first, npoly, nlon, nlat):
    n, m = xyz.shape[:2]
    dlon = 2 * np.pi / nlon
    south = np.sin(-np.pi / 2 + np.pi * np.arange(nlat + 1) / nlat)   # z of the parallels
    south[0], south[-1] = -1, 1
    r = np.hypot(xyz[..., 0], xyz[..., 1])
    pole = r < POLE
    lon = np.arctan2(xyz[..., 1], xyz[..., 0])
    tan = xyz[..., 2] / np.where(pole, 1, r)

    # Sides, from vertex i to i+1. Those that end at a pole are meridians: no change of longitude, no contribution
    nxt = np.roll(np.arange(m), -1)
    dl = np.remainder(lon[:, nxt] - lon + np.pi, 2 * np.pi) - np.pi
    dl[pole | pole[:, nxt]] = 0
    turn = np.rint(dl.sum(1) / (2 * np.pi)).astype(int) * ~pole.any(1)   # +1: contains the north pole, -1: the south pole
    p, i = np.nonzero(np.abs(dl) > 1e-15)
    l1, d, t1, t2 = lon[p, i], dl[p, i], tan[p, i], tan[p, nxt[i]]

    # Pieces of the side z = 1: around the pole, or between the two sides that meet at a vertex at the pole
    q = np.flatnonzero(turn == 1)
    pp, pi = np.nonzero(pole & (xyz[..., 2] > 0))
    before, after = lon[pp, pi - 1], lon[pp, nxt[pi]]
    top_poly = np.r_[q, pp]
    top_lon = np.r_[np.full(len(q), np.pi), before]
    top_d = np.r_[np.full(len(q), -2 * np.pi), np.remainder(after - before + np.pi, 2 * np.pi) - np.pi]

    # Eastward sides with a sign, cut where they are furthest from the equator: latitude is then monotonic
    west = d < 0
    sign = np.where(west, -1.0, 1.0)
    l1, d = np.where(west, l1 + d, l1), np.abs(d)
    t1, t2 = np.where(west, t2, t1), np.where(west, t1, t2)
    c = (t2 - t1 * np.cos(d)) / np.sin(d)
    apex = np.remainder(np.arctan2(c, t1), np.pi)
    cut = (apex > 0) & (apex < d)
    u1, u2 = np.r_[np.zeros(len(d)), apex[cut]], np.r_[np.where(cut, apex, d), d[cut]]
    edge = np.r_[np.arange(len(d)), np.flatnonzero(cut)]

    def meridians(l1, u1, u2):
        """Cuts [l1+u1, l1+u2] at the meridians: item, column and ends of each piece"""
        k1 = np.floor((l1 + u1 + np.pi) / dlon).astype(int)
        k2 = np.maximum(np.ceil((l1 + u2 + np.pi) / dlon).astype(int) - 1, k1)
        item, k = expand(k2 - k1 + 1)
        k = k + k1[item]
        a = np.maximum(u1[item], k * dlon - np.pi - l1[item])
        b = np.minimum(u2[item], (k + 1) * dlon - np.pi - l1[item])
        return item, np.remainder(k, nlon), a, np.maximum(a, b)

    item, col, a, b = meridians(l1[edge], u1, u2)
    edge = edge[item]
    p, sign, t1, c, d = p[edge], sign[edge], t1[edge], c[edge], d[edge]

    # Cut at the parallels
    def row_of(t):
        return np.clip(np.floor((np.arctan(t) + np.pi / 2) / (np.pi / nlat)).astype(int), 0, nlat - 1)
    ja, jb = row_of(tan_lat(t1, c, a)), row_of(tan_lat(t1, c, b))
    item, k = expand(np.abs(jb - ja) + 1)
    up = np.where(jb >= ja, 1, -1)[item]
    row = ja[item] + up * k
    amplitude, phase = np.hypot(t1, c), np.arctan2(c, t1)
    # Longitude, from the side's start, at which the piece leaves its row through the parallel number line
    line = np.where(up > 0, row + 1, row)
    tan_line = np.tan(-np.pi / 2 + np.pi * line / nlat)
    angle = np.arccos(np.clip(tan_line / np.where(amplitude > 0, amplitude, 1)[item], -1, 1))
    middle = ((a + b) / 2)[item]
    branch = np.where(np.sin(middle - phase[item]) >= 0, 1, -1)       # after or before the northernmost point
    leave = np.remainder(phase[item] + branch * angle - middle + np.pi, 2 * np.pi) - np.pi + middle
    last = k == np.abs(jb - ja)[item]
    leave = np.where(last, b[item], np.clip(leave, a[item], b[item]))
    enter = np.where(k == 0, a[item], np.r_[0, leave[:-1]])
    leave = np.maximum(enter, leave)
    p, sign, col, t1, c = p[item], sign[item], col[item], t1[item], c[item]
    du = leave - enter
    integral = area_to_equator(tan_lat(t1, c, enter), tan_lat(t1, c, leave), du)

    # The pieces of z = 1, in the last row
    item, k, a, b = meridians(top_lon + np.minimum(top_d, 0), np.zeros(len(top_d)), np.abs(top_d))
    p = np.r_[p, top_poly[item]]
    sign = np.r_[sign, np.sign(top_d)[item]]
    col, row = np.r_[col, k], np.r_[row, np.full(len(k), nlat - 1)]
    du, integral = np.r_[du, b - a], np.r_[integral, b - a]

    # Own row, and the whole height of the rows below it down to the polygon's lowest one (the rest would cancel)
    low = np.full(n, nlat - 1)
    np.minimum.at(low, p, row)
    low[(turn == -1) | (pole & (xyz[..., 2] < 0)).any(1)] = 0
    item, k = expand(row - low[p])
    below = low[p][item] + k
    rows = np.r_[row, below] * nlon + np.r_[col, col[item]]
    areas = np.r_[-sign * (integral - south[row] * du), -(sign * du)[item] * (south[below + 1] - south[below])]
    out = coo_matrix((areas, (rows, first + np.r_[p, p[item]])), shape=(nlon * nlat, npoly)).tocsr()
    out.data[np.abs(out.data) < 1e-16] = 0                               # round-off
    out.eliminate_zeros()
    return out


class Grid:
    """Cells of an export on the unit sphere"""

    def __init__(self, data, kind):
        cells = data.GetPolys() if kind == "tri" else data.GetCells()
        points = vtk_to_numpy(data.GetPoints().GetData()).astype(float)
        self.points = points
        self.cells = vtk_to_numpy(cells.GetConnectivityArray()).reshape(data.GetNumberOfCells(), -1).copy()
        length = np.linalg.norm(points, axis=1)
        self.radius = round(float(np.median(length)), 1)
        unit = points / length[:, None]
        unit[np.hypot(unit[:, 0], unit[:, 1]) < POLE, :2] = 0
        self.xyz = unit[self.cells]
        self.area = polygon_areas(self.xyz)
        if self.area.min() <= 0:
            sys.exit("a cell of the export has no area, or its vertices are not counterclockwise")

    def same(self, other):
        return other is not None and np.array_equal(self.points, other.points) and np.array_equal(self.cells, other.cells)

    def lonlat(self):
        """Centres and vertices in degrees; the vertices' longitudes are within 180 degrees of the centre's"""
        centre = self.xyz.mean(1)
        lon0, lat0 = np.arctan2(centre[:, 1], centre[:, 0]), np.arctan2(centre[:, 2], np.hypot(centre[:, 0], centre[:, 1]))
        r = np.hypot(self.xyz[..., 0], self.xyz[..., 1])
        lon = np.arctan2(self.xyz[..., 1], self.xyz[..., 0])
        lon = lon0[:, None] + np.where(r == 0, 0, np.remainder(lon - lon0[:, None] + np.pi, 2 * np.pi) - np.pi)
        return [np.degrees(x) for x in (lon0, lat0, lon, np.arctan2(self.xyz[..., 2], r))]


# ---- Output file ----------------------------------------------------------------------------------------------------
class Output:
    """NetCDF file written with netCDF4 or scipy, under a temporary name until it is complete"""

    def __init__(self, path, library, level):
        self.path, self.tmp = path, path.with_name(path.name + ".tmp")
        self.library, self.level = library, level
        path.parent.mkdir(parents=True, exist_ok=True)
        if library == "netCDF4":
            import netCDF4
            self.nc = netCDF4.Dataset(self.tmp, "w", format="NETCDF4")
        else:
            from scipy.io import netcdf_file
            self.nc = netcdf_file(str(self.tmp), "w", version=2)

    def dimension(self, name, size):
        self.nc.createDimension(name, size)

    def variable(self, name, kind, dims, missing=False, chunks=None, **attributes):
        if self.library == "netCDF4":
            pack = dict(zlib=True, shuffle=True, complevel=self.level) if self.level and len(dims) > 1 else {}
            v = self.nc.createVariable(name, kind, dims, fill_value=FILL if missing else None, chunksizes=chunks, **pack)
            v.set_auto_maskandscale(False)
        else:
            v = self.nc.createVariable(name, kind, dims)
            if not dims:
                v.__dict__["_shape"] = (0,)   # scipy would write a scalar after the time-dependent data, which is not valid
            if missing:
                v._FillValue = FILL
        for key, value in attributes.items():
            if value is not None:
                setattr(v, key, value)
        return v

    def attributes(self, **attributes):
        for key, value in attributes.items():
            setattr(self.nc, key, value)

    def close(self):
        self.nc.close()
        os.replace(self.tmp, self.path)

    def abandon(self):
        if self.library == "netCDF4":
            self.nc.close()
        self.tmp.unlink(missing_ok=True)


class Converter:
    def __init__(self, args, exports, days):
        self.args, self.exports, self.days = args, exports, days
        names = {n for e in exports for n in self.names(e)}
        self.compressible = "Ps" in names
        self.table = ATMOSPHERE if self.compressible else OCEAN
        layered = [n for n in names if n not in ONCE and n in self.table]
        available = [n for n in self.table if n in layered or n in ONCE and n in names or n == "Pressure" and "P/Ps" in names]
        self.surface = 0 in exports[0].layers
        if self.surface:
            available.append("Surface")
        # The layers' vertical position is always written
        self.position = "Pressure" if self.compressible else "Geopot_Height"
        self.fields = available
        if args.fields:
            wanted = {name.strip() for name in args.fields.split(",")}
            by_name = {x: n for n in available for x in (n, self.table[n][0])}   # name in the export or in the file
            if bad := sorted(wanted - by_name.keys()):
                sys.exit(f"no field {', '.join(bad)}; the exports have {', '.join(self.table[n][0] for n in available)}")
            chosen = {by_name[w] for w in wanted}
            self.fields = [n for n in available if n in chosen or n == self.position]
        every = [k for k in exports[0].layers if k > 0]
        for e in exports:
            if [k for k in e.layers if k > 0] != every:
                sys.exit(f"export {e.t} does not have the same layers as export {exports[0].t}")
        self.layers = parse_layers(args.layers, every) if args.layers else every
        self.top = every[-1]
        # Land, from the penalization mask
        self.land = not self.compressible and "Penalization" in names and not args.keep_land
        self.land_layers = self.land and any("Penalization_001" in e.names for e in exports if e.format == "xml")
        if not self.compressible and "Penalization" not in names:
            print("Warning: the hexagon export does not hold the land mask: land is not marked, and is included in the means")
        if self.land and any(e.format == "legacy" for e in exports):
            print("Warning: exports of this earlier version hold the land mask of layer 1 only: it is used for every layer")

    @staticmethod
    def names(e):
        """Field names of an export without the layer number"""
        if e.format == "xml":
            return {re.sub(r"_\d{3}$", "", n) for n in e.names}
        cd = e.layer(e.layers[-1]).GetCellData()
        return {cd.GetArrayName(i) for i in range(cd.GetNumberOfArrays())}

    # ---- reading ----------------------------------------------------------------------------------------------------
    def read(self, e, k, names):
        """Fields of layer k in single precision, one column per name; also the dataset"""
        data = e.layer(k)
        if self.args.level is not None:
            self.keep = vtk_to_numpy(data.GetCellData().GetArray("Level")).astype(int) == self.args.level
        cd = data.GetCellData()

        def get(name):
            a = vtk_to_numpy(cd.GetArray(name))
            return a if self.args.level is None else a[self.keep]
        out = []
        for n in names:
            if n == "Pressure":
                out.append((get("P/Ps").astype(float) * get("Ps")).astype(np.float32))
            elif n == "Surface":
                out.append(get("Temperature" if self.compressible else "Density"))
            else:
                out.append(get(n))
        return data, [a.astype(np.float32) for a in out]

    def grid(self, data, e):
        g = Grid(data, e.grid)
        if self.args.level is not None:
            g.cells, g.xyz, g.area = g.cells[self.keep], g.xyz[self.keep], g.area[self.keep]
        return g

    def sea(self, e, k):
        """Sea fraction of the cells in layer k"""
        return 1 - np.clip(self.read(e, k, ["Penalization"])[1][0].astype(float), 0, 1)

    # ---- the file's variables -----------------------------------------------------------------------------------------
    def define(self, out, horizontal, other, exports, mean, coordinates, radius):
        """Dimensions (horizontal and other: names and sizes), time, layer and the fields. exports: those of the file and
        their times; mean: the values are means over the cells; coordinates: names of the horizontal coordinates if they
        are not the dimensions"""
        comment = ("Means of the model's cells weighted by the areas of overlap: the global mean of each field is that of "
                   "the export" if "lat" in horizontal else "Values of the model's cells, unchanged")
        if self.land:
            comment += (". Land, from the penalization mask, is missing where the sea fraction is below "
                        f"{self.args.min_sea_fraction:g}; weight means by cell_area * sea_fraction"
                        + (" (that of the top layer for fields without layers)" if self.land_layers else ""))
        out.attributes(Conventions="CF-1.11", title=f"WAVETRISK run {self.args.run}",
                       source="WAVETRISK adaptive wavelet model on an icosahedral C-grid", run_id=self.args.run, comment=comment,
                       history=f"{datetime.now(timezone.utc):%Y-%m-%dT%H:%M:%SZ} vtk2netcdf.py {' '.join(sys.argv[1:])}")
        out.dimension("time", None)                                # scipy: the unlimited dimension first
        out.dimension("layer", len(self.layers))
        for name, size in (horizontal | other).items():
            out.dimension(name, size)
        chunk = self.shape = tuple(horizontal.values())
        horizontal = tuple(horizontal)
        start = self.args.start_date or ("0001-03-22" if self.compressible else "0001-01-01")
        t = out.variable("time", "f8", ("time",), standard_name="time", long_name="model time", axis="T",
                         units=f"days since {start} 00:00:00", calendar="365_day")
        x = out.variable("export", "i4", ("time",), long_name="number of the export", units="1")
        for i, (e, day) in enumerate(exports):
            t[i], x[i] = day, e.t
        k = out.variable("layer", "i4", ("layer",), standard_name="model_level_number", units="1", axis="Z", positive="up",
                         long_name="model layer, 1 is the lowest")
        k[:] = np.array(self.layers, dtype=np.int32)
        crs = out.variable("crs", "i4", (), grid_mapping_name="latitude_longitude", earth_radius=np.float64(radius),
                           longitude_of_prime_meridian=np.float64(0))
        crs[...] = 0
        common = dict(grid_mapping="crs", cell_measures="area: cell_area")
        dims2, dims3 = ("time", *horizontal), ("time", "layer", *horizontal)
        chunk2, chunk3 = (1, *chunk), (1, 1, *chunk)
        lonlat = {"coordinates": coordinates} if coordinates else {}
        self.v = {}
        if self.land:
            per_layer = self.land_layers
            self.v["sea"] = out.variable("sea_fraction", "f4", dims3 if per_layer else dims2,
                                         chunks=chunk3 if per_layer else chunk2,
                                         standard_name="sea_area_fraction", units="1", **common, **lonlat,
                                         long_name="fraction of the cell that is sea (1 - penalization mask)")
        for n in self.fields:
            name, units, standard, long_name = self.table[n]
            two = n in ONCE or n == "Surface"
            if n == "Level":
                self.v[n] = out.variable(name, "i4", dims2, chunks=chunk2, units=units, long_name=long_name, **common, **lonlat,
                                         cell_methods="time: point" + (" area: maximum" if horizontal == ("lat", "lon") else ""))
                continue
            where = " where sea" if self.land and mean and n != "Topography" and horizontal == ("lat", "lon") else ""
            # The vertical position (self.position) is not named in "coordinates": CDO stops at an auxiliary coordinate that
            # depends on time, layer and cell, or does not show it as a variable
            self.v[n] = out.variable(
                name, "f4", dims2 if two else dims3, missing=self.land and n != "Topography", chunks=chunk2 if two else chunk3,
                standard_name=standard, long_name=long_name, units=units, **common, **lonlat,
                units_metadata="temperature: on_scale" if units == "K" else None,
                cell_methods="time: point" + (f" area: mean{where}" if mean else ""))

    def write_export(self, i, e, remap):
        """Writes export e as time i; remap gives the output values of fields (and their sea fraction) on the output grid"""
        once = [n for n in self.fields if n in ONCE]
        shape = self.shape
        sea = self.sea(e, self.top) if self.land else None
        if self.land and not self.land_layers:
            remap.set_sea(sea)
            self.v["sea"][i] = remap.fraction.astype(np.float32).reshape(shape)
        elif self.land:
            remap.set_sea(sea)                                    # layer-independent fields: the sea at the surface
        _, values = self.read(e, self.layers[0], once)
        for n, a in zip(once, values):
            self.v[n][i] = (remap.maximum(a) if n == "Level" else remap.mean([a], n != "Topography")[0]).reshape(shape)
        if "Surface" in self.fields:
            self.v["Surface"][i] = remap.mean(self.read(e, 0, ["Surface"])[1])[0].reshape(shape)
        names = [n for n in self.fields if n not in ONCE and n != "Surface"]
        for j, k in enumerate(self.layers):
            if self.land_layers:
                remap.set_sea(self.sea(e, k))
                self.v["sea"][i, j] = remap.fraction.astype(np.float32).reshape(shape)
            for n, a in zip(names, remap.mean(self.read(e, k, names)[1])):
                self.v[n][i, j] = a.reshape(shape)


class Unchanged:
    """Output on the export's own cells"""

    def __init__(self, min_sea):
        self.min_sea, self.fraction = min_sea, None

    def set_sea(self, sea):
        self.fraction = sea

    def mean(self, fields, land=True):
        if self.fraction is None or not land:
            return fields
        return [np.where(self.fraction >= self.min_sea, a, FILL) for a in fields]

    def maximum(self, a):
        return a.astype(np.int32)


class Remap:
    """Area-weighted means over the cells of the longitude-latitude grid"""

    def __init__(self, grid, nlon, nlat, min_sea):
        self.w = overlap_areas(grid.xyz, nlon, nlat)
        self.min_sea, self.fraction = min_sea, None
        edges = np.sin(-np.pi / 2 + np.pi * np.arange(nlat + 1) / nlat)
        cell = np.repeat(np.diff(edges) * 2 * np.pi / nlon, nlon)
        self.covered = np.asarray(self.w.sum(axis=1)).ravel()
        gap = np.abs(self.covered / cell - 1).max()
        lost = np.abs(np.asarray(self.w.sum(axis=0)).ravel() / grid.area - 1).max()
        if gap > 1e-3 or lost > 1e-6:
            sys.exit(f"the export's cells do not cover the sphere once (cell covered to {gap:.1e}, areas kept to {lost:.1e})")

    def set_sea(self, sea):
        self.ws = self.w.multiply(sea[None, :]).tocsr()
        self.sea_area = np.asarray(self.ws.sum(axis=1)).ravel()
        self.fraction = np.clip(self.sea_area / self.covered, 0, 1)

    def mean(self, fields, land=True):
        if not fields:
            return []
        values = np.stack(fields, axis=1).astype(float)
        if self.fraction is None or not land:
            return list((self.w @ values / self.covered[:, None]).astype(np.float32).T)
        keep = (self.fraction >= self.min_sea) & (self.sea_area > 0)
        mean = (self.ws @ values) / np.where(keep, self.sea_area, 1)[:, None]
        return list(np.where(keep[:, None], mean, FILL).astype(np.float32).T)

    def maximum(self, a):
        return np.maximum.reduceat(a[self.w.indices], self.w.indptr[:-1]).astype(np.int32)


# ---- Command line -----------------------------------------------------------------------------------------------------
def parse_layers(text, every):
    """Layers of a list such as 1,5,10-20"""
    out = set()
    try:
        for part in text.split(","):
            a, _, b = part.partition("-")
            out |= set(range(int(a), int(b or a) + 1))
    except ValueError:
        sys.exit(f"--layers {text}: expected numbers and ranges, such as 1,5,10-20")
    if not out or not out <= set(every):
        sys.exit(f"--layers {text}: the exports have layers {every[0]}-{every[-1]}")
    return sorted(out)


def find_exports(args):
    """The exports from t1 to t2 and their times [day]"""
    kind, d = "hex" if args.hex else "tri", args.input_dir
    index = read_index(d / f"{args.run}_saves.txt")
    exports, days, absent = [], [], []
    for t in range(args.t1, args.t2 + 1):
        path = export_path(args.run, t, kind, d)
        if not (path.is_file() or old_archive_path(args.run, t, kind, d).is_file()
                or (d / old_layer_name(args.run, 1, t, kind)).is_file()):
            absent.append(str(t))
            continue
        e = Export(args.run, t, kind, d)
        day = export_time(path) if e.format == "xml" else None
        if day is None and ("export", t) in index:
            day = float(index["export", t]["day"])
        if day is None and args.step_days is not None:
            day = t * args.step_days
        if day is None:
            sys.exit(f"export {t} holds no time: build {args.run}_saves.txt with save_index.py, or give --step-days")
        if days and day <= days[-1]:
            sys.exit(f"export {t} (day {day:g}) is not later than export {exports[-1].t} (day {days[-1]:g}): it was left by an "
                     "earlier run, choose t1 and t2 to leave it out")
        exports.append(e)
        days.append(day)
    if not exports:
        last = f" to number {args.t2}" if args.t2 > args.t1 else ""
        sys.exit(f"no export {export_path(args.run, args.t1, kind).name}{last} in {d}")
    if absent:
        print(f"Not found, left out: export {', '.join(absent)}")
    return exports, days


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run", help="run name (run_id)")
    p.add_argument("t1", type=int, help="first export")
    p.add_argument("t2", type=int, nargs="?", help="last export (default: t1)")
    p.add_argument("--grid", choices=("lonlat", "native"), default="lonlat", help="output grid (default: lonlat)")
    p.add_argument("--resolution", type=float, metavar="DEG",
                   help="longitude-latitude spacing in degrees, a fraction of 180 "
                        "(default: 64/2^J, J the finest level in the exports: 1 for J = 6)")
    p.add_argument("--fields", help="fields to write, such as Temperature,Velocity_Zonal (default: all)")
    p.add_argument("--layers", help="layers to write, such as 1,5,10-20 (default: all)")
    p.add_argument("--hex", action="store_true", help="read the hexagon exports, _hex.vtu")
    p.add_argument("--level", type=int, metavar="J", help="hexagon exports: only the hexagons of level J")
    p.add_argument("--min-sea-fraction", type=float, default=0.01, metavar="F",
                   help="cells with a smaller sea fraction are missing (default: 0.01)")
    p.add_argument("--keep-land", action="store_true", help="ignore the land mask: no missing values, means over whole cells")
    p.add_argument("--start-date", metavar="YYYY-MM-DD",
                   help="date of time 0 (default: 0001-03-22, the climate case's, or 0001-01-01 for the ocean); years of 365 days")
    p.add_argument("--step-days", type=float, metavar="D", help="for exports that hold no time: time = number x D days")
    p.add_argument("--input-dir", type=Path, default=Path("."), help="directory of the exports (default: this one)")
    p.add_argument("--output", type=Path, help="output file, or with --grid native and several exports the output directory")
    p.add_argument("--library", choices=("netCDF4", "scipy"), help="default: netCDF4 if it is installed, else scipy")
    p.add_argument("--compression", type=int, choices=range(10), default=1, metavar="0-9",
                   help="zlib level, netCDF4 only (default: 1; 4 gives files 2%% smaller)")
    a = p.parse_args()
    a.t2 = a.t1 if a.t2 is None else a.t2
    if not 0 <= a.t1 <= a.t2:
        p.error("expected 0 <= t1 <= t2")
    if not 0 < a.min_sea_fraction <= 1:
        p.error("--min-sea-fraction must be in (0, 1]")
    if a.level is not None and not a.hex:
        p.error("--level is for hexagon exports (--hex)")
    if a.start_date and not re.fullmatch(r"\d{4}-\d{2}-\d{2}", a.start_date):
        p.error("--start-date must be YYYY-MM-DD")
    if a.resolution is not None:
        if a.resolution <= 0 or abs(180 / a.resolution - round(180 / a.resolution)) > 1e-6:
            p.error("180 must be a multiple of --resolution")
    if a.library is None:
        try:
            import netCDF4  # noqa: F401
            a.library = "netCDF4"
        except ImportError:
            a.library = "scipy"
            print("netCDF4 is not installed: writing NetCDF-3 with scipy, not compressed")
    return a


def check_levels(args, e, levels):
    """Hexagons of different levels overlap: a longitude-latitude mean needs one complete level"""
    count = dict(zip(*np.unique(levels, return_counts=True)))
    complete = [int(j) for j, n in count.items() if n == 10 * 4**int(j) + 2]
    if args.level is None and len(count) > 1 or args.level is not None and args.level not in complete:
        sys.exit(f"export {e.t}: hexagons of different levels overlap, so the longitude-latitude grid needs one complete level: "
                 f"--level {' or '.join(map(str, complete))}. The triangle export has no such limit")


def write_lonlat(args, conv):
    finest = 0
    for e in conv.exports:
        levels = e.arrays(conv.layers[0], ["Level"])[0]
        if args.hex:
            check_levels(args, e, levels)
        finest = max(finest, int(levels.max()) if args.level is None else args.level)
    # 4 degrees at level 4, halved at each level: about the spacing of the nodes
    nlat = round(180 / args.resolution) if args.resolution else 45 * 2**max(finest - 4, 0)
    nlon = 2 * nlat
    path = args.output or Path(f"{args.run}_lonlat.nc")
    out = Output(path, args.library, args.compression)
    try:
        last = remap = None
        for i, e in enumerate(conv.exports):
            grid = conv.grid(conv.read(e, conv.layers[0], [])[0], e)
            if i == 0:
                conv.define(out, {"lat": nlat, "lon": nlon}, {"bnds": 2}, list(zip(conv.exports, conv.days)),
                            True, None, grid.radius)
                for name, n, start, full, word, axis in (("lat", nlat, -90, 180, "north", "Y"),
                                                         ("lon", nlon, -180, 360, "east", "X")):
                    side = start + full * np.arange(n + 1) / n
                    v = out.variable(name, "f8", (name,), standard_name={"lat": "latitude", "lon": "longitude"}[name],
                                     long_name={"lat": "latitude", "lon": "longitude"}[name], units=f"degrees_{word}", axis=axis,
                                     bounds=f"{name}_bnds")
                    v[:] = (side[1:] + side[:-1]) / 2
                    v = out.variable(f"{name}_bnds", "f8", (name, "bnds"))
                    v[:] = np.stack((side[:-1], side[1:]), axis=1)
                    if name == "lat":
                        band = np.diff(np.sin(np.radians(side))) * 2 * np.pi / nlon * grid.radius**2
                v = out.variable("cell_area", "f8", ("lat", "lon"), standard_name="cell_area", long_name="area of the cell",
                                 units="m2", grid_mapping="crs")
                v[:] = np.repeat(band[:, None], nlon, axis=1)
            if not grid.same(last):
                remap = Remap(grid, nlon, nlat, args.min_sea_fraction)
                last = grid
            conv.write_export(i, e, remap)
            print(f"Export {e.t}: day {conv.days[i]:.6g}, {len(grid.area)} cells", flush=True)
    except BaseException:
        out.abandon()
        raise
    out.close()
    print(f"Wrote {path}: {len(conv.exports)} times, {len(conv.layers)} layers, {nlat} x {nlon} cells of {180 / nlat:g} degrees, "
          f"{path.stat().st_size / 1e6:.1f} MB")


def write_native(args, conv):
    for e, day in zip(conv.exports, conv.days):
        name = f"{args.run}_{e.t:04d}_native.nc"
        path = args.output or Path(name)
        if args.output and (len(conv.exports) > 1 or args.output.is_dir()):
            path = args.output / name
        grid = conv.grid(conv.read(e, conv.layers[0], [])[0], e)
        out = Output(path, args.library, args.compression)
        try:
            ncell, nvert = grid.cells.shape
            conv.define(out, {"cell": ncell}, {"vertices": nvert}, [(e, day)], not args.hex, "lat lon", grid.radius)
            lon, lat, lonv, latv = grid.lonlat()
            for n, centre, vertices, standard, word in (("lat", lat, latv, "latitude", "north"),
                                                             ("lon", lon, lonv, "longitude", "east")):
                v = out.variable(n, "f8", ("cell",), standard_name=standard, long_name=f"{standard} of the cell's centre",
                                 units=f"degrees_{word}", bounds=f"{n}_bnds")
                v[:] = centre
                v = out.variable(f"{n}_bnds", "f8", ("cell", "vertices"))
                v[:] = vertices
            v = out.variable("cell_area", "f8", ("cell",), standard_name="cell_area", units="m2",
                             coordinates="lat lon", grid_mapping="crs", long_name="area of the cell (sides are great circles)")
            v[:] = grid.area * grid.radius**2
            conv.write_export(0, e, Unchanged(args.min_sea_fraction))
        except BaseException:
            out.abandon()
            raise
        out.close()
        if args.hex and abs(grid.area.sum() / (4 * np.pi) - 1) > 1e-3:
            print("Warning: hexagons of different levels overlap: choose those of one Level before taking a mean (or use --level)")
        print(f"Wrote {path}: day {day:.6g}, {len(conv.layers)} layers, {ncell} cells, "
              f"{path.stat().st_size / 1e6:.1f} MB", flush=True)


def main():
    args = parse_args()
    exports, days = find_exports(args)
    conv = Converter(args, exports, days)
    (write_lonlat if args.grid == "lonlat" else write_native)(args, conv)


if __name__ == "__main__":
    main()
