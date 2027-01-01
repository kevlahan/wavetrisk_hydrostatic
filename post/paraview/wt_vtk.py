"""Reading WaveTRISK VTK exports, in the current format and the old one.

Current format: one VTK XML file per export, <run>_<tttt>_tri.vtp (triangle grid, vtkPolyData) or <run>_<tttt>_hex.vtu
(hexagon grid, vtkUnstructuredGrid). It holds the grid once, the fields that do not depend on the layer once (Level,
Topography, Penalization or Mask, Ps or Eta), and every other field once per layer with the layer number in its name
(Velocity_Zonal_001, ...); Penalization is per layer (Penalization_001, ...) when the mask differs between layers. Layer
000 (surface, Simple physics) holds the surface temperature only (Temperature_000). Field data: Layers (the layer
numbers), TimeValue [day]. Arrays are zlib-compressed; vtkXMLPolyDataReader reads only the arrays selected.

Old format: <run>_tri_<tttt>.vtk.tgz holding one legacy file <run>_tri_<kkk>_<tttt>.vtk per layer, each with the grid
and all twelve fields under their plain names; the files may also have been extracted already.

Export(run, t).layer(k) returns layer k of either format as a dataset with the old array names and order, so a script
written for the old per-layer files reads both.

    from wt_vtk import Export
    e = Export("SimpleJ5Z30", 12)          # finds <run>_0012_tri.vtp, else the old archive or files
    e.layers                                # [0, 1, ..., 30] or [1, ..., 30]
    data = e.layer(5)                       # vtkPolyData of layer 5: Level, ..., P/Ps, dz
    every = e.all_layers()                  # vtkPolyData of the whole export (current format only)
    e = open_export("SimpleJ5Z30_0012_tri.vtp")   # the same, from a file name
    u, pps = e.arrays(5, ["Velocity_Zonal", "P/Ps"])   # numpy arrays of layer 5 only
"""
import re
import tarfile
from pathlib import Path

import numpy as np
from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy
from vtkmodules.vtkCommonCore import vtkCharArray
from vtkmodules.vtkCommonDataModel import vtkPolyData, vtkUnstructuredGrid
from vtkmodules.vtkIOLegacy import vtkDataSetReader
from vtkmodules.vtkIOXML import vtkXMLPolyDataReader, vtkXMLUnstructuredGridReader

# Layer-independent fields in file order, then the layer's own fields, as the old per-layer files held them
FIXED = ("Level", "Topography", "Penalization", "Mask", "Ps", "Eta")
OWN = ("Temperature", "Density", "Velocity_Zonal", "Velocity_Meridional", "OMEGA", "Velocity_Vertical",
       "Vorticity", "Geopot_Height", "P/Ps", "dz")


def export_path(run, t, grid="tri", directory="."):
    """Path of an export in the current format (it may not exist)"""
    return Path(directory) / f"{run}_{t:04d}_{grid}.{'vtp' if grid == 'tri' else 'vtu'}"


def old_archive_path(run, t, grid="tri", directory="."):
    return Path(directory) / f"{run}_{grid}_{t:04d}.vtk.tgz"


def old_layer_name(run, k, t, grid="tri"):
    return f"{run}_{grid}_{k:03d}_{t:04d}.vtk"


EXPORT_RE = re.compile(r"^(?P<run>.+)_(?P<t>\d{4})_(?P<grid>tri|hex)\.(vtp|vtu)$")
OLD_ARCHIVE_RE = re.compile(r"^(?P<run>.+)_(?P<grid>tri|hex)_(?P<t>\d{4})\.vtk\.tgz$")


def parse_export(path):
    """(run, t, grid) of an export's file name, current format or old archive; None if the name is not an export's"""
    name = Path(path).name
    m = EXPORT_RE.match(name)
    if m and (m["grid"] == "tri") == name.endswith(".vtp"):
        return m["run"], int(m["t"]), m["grid"]
    m = OLD_ARCHIVE_RE.match(name)
    if m:
        return m["run"], int(m["t"]), m["grid"]
    return None


def open_export(path):
    """Export of a file name <run>_<tttt>_tri.vtp, <run>_<tttt>_hex.vtu or an old archive <run>_tri_<tttt>.vtk.tgz"""
    parsed = parse_export(path)
    if parsed is None:
        raise ValueError(f"{path} is not a WaveTRISK export")
    run, t, grid = parsed
    return Export(run, t, grid, Path(path).parent)


def header_counts(path):
    """(number of points, number of cells) read from the XML header of a current-format export, without reading data"""
    with open(path, "rb") as f:
        head = b""
        while b"<Piece" not in head or b">" not in head[head.find(b"<Piece"):]:
            chunk = f.read(65536)
            if not chunk:
                break
            head += chunk
    piece = re.search(rb"<Piece([^>]*)>", head).group(1).decode()
    n = dict(re.findall(r'(\w+)="(\d+)"', piece))
    return int(n["NumberOfPoints"]), int(n.get("NumberOfPolys", n.get("NumberOfCells")))


def read_legacy(path=None, contents=None):
    """Old per-layer legacy file (from disk, or its bytes) as a dataset with all its arrays"""
    reader = vtkDataSetReader()
    if contents is None:
        reader.SetFileName(str(path))
    else:
        chars = vtkCharArray()
        chars.SetVoidArray(contents, len(contents), 1)
        reader.ReadFromInputStringOn()
        reader.SetInputArray(chars)
    reader.ReadAllScalarsOn()
    reader.ReadAllVectorsOn()
    reader.ReadAllFieldsOn()
    reader.Update()
    data = reader.GetOutput()
    if reader.GetErrorCode() or data is None or not data.GetNumberOfCells():
        raise ValueError(f"cannot read the legacy VTK layer {path}")
    return data


def same_grid(a, b):
    """Whether two datasets have the same points (to single precision) and the same cells in the same order. The numbers of
    points and cells can agree between two adapted grids that refine different places"""
    if (a.GetNumberOfPoints(), a.GetNumberOfCells()) != (b.GetNumberOfPoints(), b.GetNumberOfCells()):
        return False
    if a.IsA("vtkImageData") or b.IsA("vtkImageData"):
        return (a.IsA("vtkImageData") and b.IsA("vtkImageData") and a.GetExtent() == b.GetExtent()
                and a.GetOrigin() == b.GetOrigin() and a.GetSpacing() == b.GetSpacing())
    p, q = (vtk_to_numpy(x.GetPoints().GetData()).astype(float) for x in (a, b))
    if p.size and np.max(np.abs(p - q)) > 1e-6 * np.max(np.abs(p)):
        return False
    c, d = (x.GetPolys() if x.IsA("vtkPolyData") else x.GetCells() for x in (a, b))
    return (np.array_equal(vtk_to_numpy(c.GetOffsetsArray()), vtk_to_numpy(d.GetOffsetsArray()))
            and np.array_equal(vtk_to_numpy(c.GetConnectivityArray()), vtk_to_numpy(d.GetConnectivityArray())))


class Export:
    """One export of a run: the current-format file if it exists, else the old archive or extracted per-layer files"""

    def __init__(self, run, t, grid="tri", directory="."):
        self.run, self.t, self.grid, self.directory = run, t, grid, Path(directory)
        self.path = export_path(run, t, grid, directory)
        if self.path.is_file():
            self.format = "xml"
            self._reader = vtkXMLPolyDataReader() if grid == "tri" else vtkXMLUnstructuredGridReader()
            self._reader.SetFileName(str(self.path))
            self._reader.UpdateInformation()
            self.names = [self._reader.GetCellArrayName(i) for i in range(self._reader.GetNumberOfCellArrays())]
            self.layers = sorted({int(m.group(1)) for n in self.names if (m := re.search(r"_(\d{3})$", n))})
        else:
            self.format = "legacy"
            self.archive = old_archive_path(run, t, grid, directory)
            files = sorted(self.directory.glob(f"{run}_{grid}_[0-9][0-9][0-9]_{t:04d}.vtk"))
            if files:
                self.layers = [int(f.name[len(run) + len(grid) + 2:][:3]) for f in files]
            elif self.archive.is_file():
                with tarfile.open(self.archive, "r:gz") as tar:
                    names = [Path(m.name).name for m in tar.getmembers() if m.isfile()]
                pat = re.compile(rf"^{re.escape(run)}_{grid}_(\d{{3}})_{t:04d}\.vtk$")
                self.layers = sorted(int(m.group(1)) for n in names if (m := pat.match(n)))
            else:
                raise FileNotFoundError(f"no export {self.path.name}, {self.archive.name} or "
                                        f"{old_layer_name(run, 1, t, grid)} in {self.directory}")

    # ---- current format -------------------------------------------------------------------------------------------
    def _read(self, names):
        """The file's grid with the cell arrays names only"""
        r = self._reader
        r.UpdateInformation()
        r.GetCellDataArraySelection().DisableAllArrays()
        for n in names:
            r.GetCellDataArraySelection().EnableArray(n)
        r.Update()
        out = (vtkPolyData if self.grid == "tri" else vtkUnstructuredGrid)()
        out.DeepCopy(r.GetOutput())
        out.GetFieldData().Initialize()   # Layers and TimeValue describe the export, not a layer
        (out.GetPolys() if self.grid == "tri" else out.GetCells()).ConvertTo64BitStorage()   # as the legacy reader
        return out

    def _xml_names(self, k):
        """(name in the file, old name) of the arrays of layer k, in the old files' order"""
        own = [n for n in OWN if f"{n}_{k:03d}" in self.names] if k > 0 else []
        pairs = []
        for n in FIXED:
            if n in self.names:
                pairs.append((n, n))
            elif n == "Penalization" and f"Penalization_{max(k, 1):03d}" in self.names:
                pairs.append((f"Penalization_{max(k, 1):03d}", n))   # layer 0: layer 1's mask, as the old files
        if k > 0:
            pairs += [(f"{n}_{k:03d}", n) for n in own]
        return pairs

    def _surface_layer(self, data):
        """Layer 0 in the old files' form: the fixed fields, Ps 0 and the other fields 0 except the surface temperature"""
        n = data.GetNumberOfCells()
        cd = data.GetCellData()
        compressible = "Ps" in self.names
        t0 = "Temperature_000" if compressible else "Density_000"
        surf = vtk_to_numpy(cd.GetArray(t0)).copy()
        cd.RemoveArray(t0)
        order = [cd.GetArray(i).GetName() for i in range(cd.GetNumberOfArrays())]
        zero = np.zeros(n, dtype=np.float32)
        names = (["Temperature", "Velocity_Zonal", "Velocity_Meridional", "OMEGA", "Vorticity", "Geopot_Height", "P/Ps", "dz"]
                 if compressible else
                 ["Density", "Velocity_Zonal", "Velocity_Meridional", "Velocity_Vertical", "Vorticity", "Geopot_Height", "P/Ps", "dz"])
        arrays = {nm: cd.GetArray(nm) for nm in order}
        for nm in order:
            cd.RemoveArray(nm)
        for nm in order:
            if nm in ("Ps", "Eta"):
                a = numpy_to_vtk(zero.copy(), deep=1); a.SetName(nm); arrays[nm] = a
            cd.AddArray(arrays[nm])
        for nm in names:
            a = numpy_to_vtk(surf if nm in ("Temperature", "Density") else zero.copy(), deep=1)
            a.SetName(nm)
            cd.AddArray(a)
        return data

    # ---- both formats ---------------------------------------------------------------------------------------------
    def layer(self, k):
        """Layer k as a dataset with the old per-layer file's arrays (names, order, types)"""
        if k not in self.layers:
            raise ValueError(f"{self.run} export {self.t}: no layer {k} (layers {self.layers[0]}-{self.layers[-1]})")
        if self.format == "legacy":
            f = self.directory / old_layer_name(self.run, k, self.t, self.grid)
            if f.is_file():
                return read_legacy(f)
            with tarfile.open(self.archive, "r:gz") as tar:
                for m in tar:
                    if Path(m.name).name == f.name:
                        return read_legacy(f, tar.extractfile(m).read())
            raise FileNotFoundError(f"{f.name} not in {self.archive}")
        pairs = self._xml_names(k) + ([("Temperature_000" if "Ps" in self.names else "Density_000", None)] if k == 0 else [])
        data = self._read([p[0] for p in pairs])
        cd = data.GetCellData()
        arrays = [(cd.GetArray(f), o) for f, o in pairs]
        for a, _ in arrays:
            cd.RemoveArray(a.GetName())
        for a, o in arrays:
            if o is not None:
                a.SetName(o)
            cd.AddArray(a)
        return self._surface_layer(data) if k == 0 else data

    def all_layers(self):
        """The whole current-format export as one dataset (every layer's arrays under their file names, no field data)"""
        if self.format != "xml":
            raise ValueError(f"{self.run} export {self.t}: an old-format export is read one layer at a time")
        return self._read(self.names)

    def arrays(self, k, names):
        """numpy arrays (one value per cell) of fields names (old names) of layer k"""
        if self.format == "xml" and k > 0:
            pairs = dict((o, f) for f, o in self._xml_names(k))
            missing = [n for n in names if n not in pairs]
            if missing:
                raise KeyError(f"{self.path.name}: no {', '.join(missing)} in layer {k}")
            data = self._read([pairs[n] for n in names])
            return [vtk_to_numpy(data.GetCellData().GetArray(pairs[n])) for n in names]
        data = self.layer(k)
        return [vtk_to_numpy(data.GetCellData().GetArray(n)) for n in names]

    def every_layer(self, layers, names, optional=()):
        """The grid and, per layer, the cell arrays names (old names) of a current-format export, read in one pass:
        (dataset, {k: {name: vtk array}}). layer(k) would read and expand the grid again for each layer. An array of optional
        that the file does not hold is left out"""
        if self.format != "xml":
            raise ValueError(f"{self.run} export {self.t}: an old-format export is read one layer at a time")
        pairs = {}
        for k in layers:
            held = dict((o, f) for f, o in self._xml_names(k))
            missing = [n for n in names if n not in held]
            if missing:
                raise ValueError(f"{self.path.name}: no {', '.join(missing)} in layer {k}")
            pairs[k] = {n: held[n] for n in (*names, *optional) if n in held}
        data = self._read(sorted({f for held in pairs.values() for f in held.values()}))
        cells = data.GetCellData()
        return data, {k: {n: cells.GetArray(f) for n, f in held.items()} for k, held in pairs.items()}

    def number_of_cells(self):
        if self.format == "xml":
            return header_counts(self.path)[1]
        return self.layer(self.layers[0] if self.layers[0] > 0 or len(self.layers) == 1 else self.layers[1]).GetNumberOfCells()
