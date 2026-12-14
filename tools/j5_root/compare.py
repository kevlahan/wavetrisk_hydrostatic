"""usage: compare.py LEGACY_DIR NEW_DIR
Compares the j5geom-*.bin dumps of tools/j5_root.f90 from the legacy grid (PARAM=param_J5) and the
640-Domain grid (PARAM=param_J5_640), bit for bit, by field and by ring (0 = interior, k = k cells into the halo)."""
import sys
from pathlib import Path
import numpy as np

NG = 55
REC = np.dtype([('d', '<i4'), ('i', '<i4'), ('j', '<i4'), ('valid', '<i4'), ('g', '<f8', NG)])
FIELDS = dict(node=(0, 3), midpt=(3, 12), ccentre=(12, 18), len=(18, 21), pedlen=(21, 24), triarea=(24, 26),
              coriolis=(26, 28), areas_part=(28, 34), hex_inv=(34, 35), overl_areas=(35, 41), I_u_wgt=(41, 50),
              mask_n=(50, 51), mask_e=(51, 54), level=(54, 55))
GEOMETRY = ('node', 'midpt', 'ccentre', 'len', 'pedlen', 'triarea', 'coriolis', 'areas_part', 'hex_inv')


def load(folder):
    recs = np.concatenate([np.fromfile(f, dtype=REC) for f in sorted(Path(folder).glob('j5geom-*.bin'))])
    order = np.lexsort((recs['i'], recs['j'], recs['d']))
    recs = recs[order]
    key = np.stack([recs['d'], recs['j'], recs['i']], axis=1)
    assert len(np.unique(key, axis=0)) == len(recs), 'duplicate records'
    return recs


def main():
    a, b = load(sys.argv[1]), load(sys.argv[2])
    assert len(a) == len(b) == 640 * 100, (len(a), len(b))
    assert (a['d'] == b['d']).all() and (a['i'] == b['i']).all() and (a['j'] == b['j']).all()
    ps = 4
    ring = np.maximum.reduce([np.zeros(len(a), int), -a['i'], a['i'] - (ps - 1), -a['j'], a['j'] - (ps - 1)])
    both = (a['valid'] == 1) & (b['valid'] == 1)
    print(f"records {len(a)}; valid legacy {int((a['valid'] == 1).sum())}, new {int((b['valid'] == 1).sum())}, both {int(both.sum())}")
    au, bu = a['g'].view('<u8'), b['g'].view('<u8')
    ok = True
    for name, (lo, hi) in FIELDS.items():
        diff = (au[:, lo:hi] != bu[:, lo:hi]).any(axis=1) & both
        row = []
        for r in range(4):
            sel = (ring == r) & both
            row.append(f"ring{r} {int(diff[sel].sum())}/{int(sel.sum())}")
        print(f"{name:12s} " + "  ".join(row))
        if diff[ring == 0].any():
            ok = False
    print('INTERIOR', 'BIT-IDENTICAL' if ok else 'DIFFERS')
    if len(sys.argv) > 3:
        geo = np.zeros(len(a), bool)
        for name in GEOMETRY:
            lo, hi = FIELDS[name]
            geo |= (au[:, lo:hi] != bu[:, lo:hi]).any(axis=1) & both
        for k in np.nonzero(geo)[0][:int(sys.argv[3])]:
            bad = [n for n in GEOMETRY if (au[k, FIELDS[n][0]:FIELDS[n][1]] != bu[k, FIELDS[n][0]:FIELDS[n][1]]).any()]
            print('geometry differs', int(a['d'][k]), int(a['i'][k]), int(a['j'][k]), 'ring', int(ring[k]), bad)


if __name__ == '__main__':
    main()
