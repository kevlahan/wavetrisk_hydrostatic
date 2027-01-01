#!/usr/bin/env python3
"""Build the index of a run's saves, <run>_saves.txt and <run>.pvd, from the saved files.

Usage: python save_index.py run [--input-dir DIR]

A run writes both files itself at every save (src/save_index.f90; manual, Section 2.2). Use this script for a run made
without them, or to complete an index that starts at a restart; it may be used while the run goes on.

  <run>_saves.txt  one line per checkpoint and export: type, number, time [day], cumulative step, file
  <run>.pvd        ParaView collection: open it to animate the run in model time

The times are those stored in the files, never estimated:
  exports      <run>_tttt_tri.vtp, <run>_tttt_hex.vtu: TimeValue in the header. An export does not hold its step: it is
               taken from the checkpoint saved with it or from the existing index, else written as "-"
  checkpoints  <run>_checkpoint_nnnn.bin.zst or .bin, versions 7, 6 and 1 (needs the zstd program): the clock (step,
               time and number of the export saved with it)
  archives     <run>_tri_tttt.vtk.tgz and extracted <run>_tri_kkk_tttt.vtk of earlier versions hold no time: it is known
               only for an export saved with a checkpoint. They are listed in the text file, not in the collection
Files whose time is not known are printed, and are not in the index. Entries of an existing index whose files are no
longer here are kept in the text file.

A restart from an earlier checkpoint leaves the previous run's later files until it overwrites them. They are listed last
in the text file and are not in the collection. They are recognized from the existing index, or because the time does not
increase with the number. Without an index, files left by a run with a longer save interval are not recognized.

Needs only the python standard library.
"""
import argparse
import os
import re
import struct
import subprocess
import sys
from pathlib import Path
from xml.sax.saxutils import quoteattr

CP_MAGIC = 0x5741564554524953
LATER_LINE = "# Files left by an earlier run, not yet overwritten (not in the .pvd file):"
DAY = 86400.0


def export_time(path):
    """TimeValue [day] in the header of a .vtp or .vtu export, None if there is none"""
    head = b""
    with open(path, "rb") as f:
        while b"</FieldData>" not in head and b"<AppendedData" not in head:
            chunk = f.read(65536)
            if not chunk:
                break
            head += chunk
    m = re.search(rb'Name="TimeValue"[^>]*>\s*([-+\d.EeDd]+)', head)
    return float(m.group(1)) if m else None


def checkpoint_clock(path):
    """(step, time [day], number of the export saved with it) of a checkpoint; ValueError if it cannot be read"""
    proc = None
    if path.suffix == ".zst":
        with open(path, "rb") as archive:   # as standard input: zstd refuses a symbolic link
            proc = subprocess.Popen(["zstd", "-dcq"], stdin=archive, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        f = proc.stdout
    else:
        f = open(path, "rb")
    try:
        magic, version, ndomain = struct.unpack("<3q", f.read(24))
        if magic != CP_MAGIC or version not in (1, 6, 7):
            raise ValueError("not a checkpoint of version 7, 6 or 1")
        f.read(4 * ndomain)                                             # loads of the Domains
        first = min(struct.unpack(f"<{ndomain}q", f.read(8 * ndomain)))  # offset of the first Domain's record
        f.read(first - 24 - 12 * ndomain)
        step, seconds, _, iwrite = struct.unpack("<idqi", f.read(24))
        return step, seconds / DAY, iwrite
    except struct.error:
        raise ValueError("incomplete or damaged file") from None
    finally:
        f.close()
        if proc:
            proc.kill()
            proc.wait()


def read_index(path):
    """{(type, number): entry} of an existing <run>_saves.txt; an entry is a dict day, step, file, later"""
    saves, later = {}, False
    if not path.is_file():
        return saves
    for line in path.read_text().splitlines():
        if line == LATER_LINE:
            later = True
        if not line.strip() or line.startswith("#"):
            continue
        try:
            kind, number, day, step, name = line.split(None, 4)
            float(day)
            saves[kind, int(number)] = dict(day=day, step=step, file=name.strip(), later=later)
        except ValueError:
            print(f"Warning: {path.name}: not a save, left out: {line}")
    return saves


def replace_file(path, text):
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(text)
    os.replace(tmp, path)


def main():
    parser = argparse.ArgumentParser(description="Build <run>_saves.txt and <run>.pvd from the saves of a run")
    parser.add_argument("run", help="run name (run_id)")
    parser.add_argument("--input-dir", type=Path, default=Path("."), help="directory of the saves (default: this one)")
    args = parser.parse_args()
    run, d, r = args.run, args.input_dir, re.escape(args.run)
    text_file, pvd_file = d / f"{run}_saves.txt", d / f"{run}.pvd"

    old = read_index(text_file)
    saves = dict(old)
    unknown = []                       # (file, reason)
    exported = {}                      # export number: (day, step) from the checkpoint saved with it
    checkpoints, exports, archives = {}, {}, {}
    for name in sorted(os.listdir(d)):
        if m := re.fullmatch(rf"{r}_checkpoint_(\d{{4}})(\.bin\.zst|\.bin|\.tgz)", name):
            if m[2] != ".bin" or int(m[1]) not in checkpoints:
                checkpoints[int(m[1])] = name          # an archive is preferred, as at a restart (sorted: .bin first)
        elif m := re.fullmatch(rf"{r}_(\d{{4}})_(tri\.vtp|hex\.vtu)", name):
            exports.setdefault(int(m[1]), []).append(name)
        elif m := (re.fullmatch(rf"{r}_(?:tri|hex)_(\d{{4}})\.vtk\.tgz", name)
                   or re.fullmatch(rf"{r}_(?:tri|hex)_\d{{3}}_(\d{{4}})\.vtk", name)):
            archives[int(m[1])] = name                 # sorted: the archive after its extracted layers

    for n, name in checkpoints.items():
        if name.endswith(".tgz"):
            unknown.append((name, "per-task checkpoint of an earlier version, no longer read"))
            continue
        try:
            step, day, iwrite = checkpoint_clock(d / name)
        except FileNotFoundError:
            sys.exit("the zstd program is needed to read the checkpoints")
        except ValueError as e:
            unknown.append((name, str(e)))
            continue
        was = old.get(("checkpoint", n))
        later = bool(was and was["later"] and was["day"] == f"{day:.9f}")
        saves["checkpoint", n] = dict(day=f"{day:.9f}", step=str(step), file=name, later=later)
        if not later:
            exported[iwrite] = (f"{day:.9f}", str(step))

    for n, names in exports.items():
        # Both grids for one number: the last one written
        name = max(names, key=lambda f: (d / f).stat().st_mtime)
        day = export_time(d / name)
        if day is None:
            unknown.append((name, "no TimeValue in the file"))
            continue
        day, was = f"{day:.9f}", old.get(("export", n))
        same = bool(was and was["day"] == day)
        step = was["step"] if same else "-"
        if step == "-" and n in exported and exported[n][0] == day:
            step = exported[n][1]
        saves["export", n] = dict(day=day, step=step, file=name, later=same and was["later"])

    for n, name in archives.items():
        if n in exports or ("export", n) in old:
            continue
        if n in exported:
            saves["export", n] = dict(day=exported[n][0], step=exported[n][1], file=name, later=False)
        else:
            unknown.append((name, "the format holds no time and no checkpoint was saved with this export"))

    # Files of an earlier run: from the first one whose time does not increase with the number
    for kind in ("checkpoint", "export"):
        last, past = None, False
        for k in sorted(k for k in saves if k[0] == kind and not saves[k]["later"]):
            past = past or (last is not None and float(saves[k]["day"]) <= last)
            saves[k]["later"] = past
            last = float(saves[k]["day"])

    for name, reason in unknown:
        print(f"Time not known, not in the index: {name} ({reason})")
    if not saves:
        sys.exit(f"no save of run {run} with a known time in {d}")

    def lines(later):
        keys = sorted((k for k in saves if saves[k]["later"] == later), key=lambda k: (float(saves[k]["day"]), k))
        return "".join(f"{k[0]:<10}{k[1]:8d} {saves[k]['day']:>18} {saves[k]['step']:>12}  {saves[k]['file']}\n" for k in keys)

    text = (f"# Saves of run {run}. To rebuild this file and the .pvd file: python save_index.py {run}\n"
            "# type      number           time [d]         step  file\n" + lines(False))
    if any(s["later"] for s in saves.values()):
        text += LATER_LINE + "\n" + lines(True)
    replace_file(text_file, text)
    print(f"Wrote {len(saves)} saves to {text_file}")

    # Collection: the present sequence's exports that are here, on the grid (triangles or hexagons) of the last one
    shown = [saves[k] for k in sorted(saves) if k[0] == "export" and not saves[k]["later"]
             and saves[k]["file"].endswith((".vtp", ".vtu")) and (d / saves[k]["file"]).is_file()]
    if shown:
        suffix = shown[-1]["file"][-4:]
        shown = [s for s in shown if s["file"].endswith(suffix)]
        replace_file(pvd_file, '<?xml version="1.0"?>\n<VTKFile type="Collection" version="0.1">\n  <Collection>\n'
                     + "".join(f'    <DataSet timestep="{s["day"]}" part="0" file={quoteattr(s["file"])}/>\n' for s in shown)
                     + "  </Collection>\n</VTKFile>\n")
        print(f"Wrote {len(shown)} exports to {pvd_file}")
    else:
        print("No .vtp or .vtu export here: no .pvd file written")


if __name__ == "__main__":
    main()
