#!/usr/bin/env python3
"""WAVETRISK standard test suite (docs/manual.md, section "Standard test suite").

usage: suite.py [--work DIR] [--groups G,G,...] [--cores N] [--launch TEMPLATE] [--store-ref] [--keep]

Runs short drake and climate tests with the executables build.sh made (WORK/bin) and prints, for each test, a line
  <test>: PASS | ...      or      <test>: FAIL | <what failed: quantity, step, layer, field, Domain>
and at the end 'SUITE PASS' or 'SUITE FAIL: <tests>'. The exit status is 0 only if every test passed.

Groups (default: all but valgrind):
  climate    Held-Suarez and Simple Physics J5J7 from a day-1 state: task-count independence, save == no save,
             restart on fewer tasks (and Domains rebalanced), VTK export on == off, regrid == no regrid, mass
  minimal    correctness check 3: J5, J5J7 and dense J5J7 (tol 0) each restart byte-identically on another task count
  layout     climate param_J5 == param_J5_640 (thresholds and dof at every step; fresh J5J7 and dense J5J7)
  drake      J6J7, 60 layers, mode_split, TKE closure off and on: the same self-consistency tests
  poison     ZERO_POISON builds: no NaN reaches a computed node, results identical to the plain build
  halo       HALO_POISON builds: the halo slots that an exchange leaves out hold NaN, 1e30 or -1e30: results identical to the
             plain build; and, as a control, not identical when an exchange leaves out one row too many
  spectra    the program spherical_harmonics: the energy spectrum and the spectral flux of a flow
             for which they are known exactly
  reference  stored results (test/suite/ref): bitwise on the machine and build that stored them, else within tolerances
  valgrind   Memcheck: climate J5J7 and drake, a few steps with a save and a restart (slow: not in the default set)

The self-consistency tests compare bitwise and hold on any machine and compiler. Every run's directory is kept in
WORK/runs/<run> (run.log, thr.txt, energy.txt, checkpoints) for inspection."""
import argparse, gzip, math, os, re, shutil, struct, subprocess, sys, tarfile, threading, time
import xml.etree.ElementTree as ET
from pathlib import Path

HERE = Path(__file__).resolve().parent
REF = HERE / 'ref'

# ---------------------------------------------------------------------------------------------------------------------
# Runs. Every run is a dict: exe (WORK/bin/<exe>), case, n (tasks), inp (test_case.in settings), env, src (restart:
# (run, checkpoint number or 'last-1')), group. Lengths are set by WT_NSTEPS / WT_SAVES (harness.py), never by
# time_end: a restart keeps the saved step counter only if time_end is unchanged, so a family shares one time_end.
# ---------------------------------------------------------------------------------------------------------------------
HS = dict(physics_type='Held_Suarez', max_level=7, zlevels=30, tol='5e-2', time_end=1200)
SI = dict(physics_type='Simple', max_level=7, zlevels=30, tol='5e-2', time_end=1200)
DR = dict(max_level=7, zlevels=60, time_end=600)
NOSAVE = 1000   # dt_write (days) beyond the run: no save
RUNS = {}


def run(name, exe, case, n, inp, env=None, src=None, group='', nsteps=None, saves=None, vg=False):
    e = {'WT_EXPORT': 'K'}
    e.update(env or {})
    if nsteps: e['WT_NSTEPS'] = str(nsteps)
    if saves: e['WT_SAVES'] = str(saves)
    RUNS[name] = dict(name=name, exe=exe, case=case, n=n, inp=dict(inp), env=e, src=src, group=group, vg=vg)


# climate Held-Suarez J5J7 (param_J5): a day-1 state (cH0, checkpoint 1), then 60 steps (dt 103.6 s)
CK = 0.02   # dt_write (days): about 17 steps
run('cH0', 'climate-J5', 'climate', 64, dict(HS, dt_write=1), group='climate', saves=1)
for r, n, dw, env in (('cH-A', 64, CK, {}), ('cH-T', 24, CK, {}), ('cH-V', 64, CK, {'WT_EXPORT': ''}),
                      ('cH-B', 64, NOSAVE, {}), ('cH-G', 64, NOSAVE, {'WT_REGRID': '0'}),
                      ('cH-M', 64, NOSAVE, {'WT_ENERGY': '1'})):
    run(r, 'climate-J5', 'climate', n, dict(HS, dt_write=dw, resume=1), env, src=('cH0', 1), group='climate', nsteps=60)
run('cH-R', 'climate-J5', 'climate', 16, dict(HS, dt_write=CK), src=('cH-A', 'first'), group='climate')
# climate Simple Physics J5J7 (adaptive time step): day-1 state, then 40 steps
run('cS0', 'climate-J5', 'climate', 64, dict(SI, dt_write=1), group='climate', saves=1)
for r, n, dw in (('cS-A', 64, CK), ('cS-T', 24, CK), ('cS-B', 64, NOSAVE)):
    run(r, 'climate-J5', 'climate', n, dict(SI, dt_write=dw, resume=1), src=('cS0', 1), group='climate', nsteps=40)
run('cS-R', 'climate-J5', 'climate', 16, dict(SI, dt_write=CK), src=('cS-A', 'first'), group='climate')
# minimal climate suite (correctness check 3): J5 uniform (dt 414 s) and dense J5J7 (tol 0), fresh starts
run('mJ5-A', 'climate-J5', 'climate', 32, dict(HS, max_level=5, dt_write=0.08), group='minimal', nsteps=40)
run('mJ5-R', 'climate-J5', 'climate', 12, dict(HS, max_level=5, dt_write=0.08), src=('mJ5-A', 'first'), group='minimal')
run('mD-A', 'climate-J5', 'climate', 64, dict(HS, tol=0, dt_write=0.012), group='minimal', nsteps=30)
run('mD-R', 'climate-J5', 'climate', 24, dict(HS, tol=0, dt_write=0.012), src=('mD-A', 'first'), group='minimal')
run('mDx-A', 'climate-J5_640', 'climate', 64, dict(HS, tol=0, dt_write=0.012), group='minimal', nsteps=30)
run('mDx-R', 'climate-J5_640', 'climate', 40, dict(HS, tol=0, dt_write=0.012), src=('mDx-A', 'first'), group='minimal')
# layout: fresh Held-Suarez J5J7, 300 steps (J6 appears), no saves, on both layouts
run('L5', 'climate-J5', 'climate', 32, dict(HS, dt_write=NOSAVE), group='layout', nsteps=300)
run('L640', 'climate-J5_640', 'climate', 64, dict(HS, dt_write=NOSAVE), group='layout', nsteps=300)
# reference only: fresh Simple Physics J5J7, 30 steps
run('rS', 'climate-J5', 'climate', 32, dict(SI, dt_write=NOSAVE), group='reference', nsteps=30)
# drake J6J7, 60 layers, mode_split (stock), fresh start, 24 steps (dt about 680 s), TKE closure off (dO) and on (dT)
DW = 0.06   # dt_write (days): about 8 steps
for f, tke in (('dO', '0'), ('dT', '1')):
    E = {'WT_TKE': tke}
    for r, n, dw, env in (('A', 64, DW, {}), ('T', 40, DW, {}), ('B', 64, NOSAVE, {})):
        run(f'{f}-{r}', 'drake-J6', 'drake', n, dict(DR, dt_write=dw), dict(E, **env), group='drake', nsteps=24)
    run(f'{f}-R', 'drake-J6', 'drake', 24, dict(DR, dt_write=DW), E, src=(f'{f}-A', 'first'), group='drake')
for r, dw, env in (('V', DW, {'WT_EXPORT': ''}), ('G', NOSAVE, {'WT_REGRID': '0'}), ('M', NOSAVE, {'WT_ENERGY': '1'})):
    run(f'dT-{r}', 'drake-J6', 'drake', 64, dict(DR, dt_write=dw), dict({'WT_TKE': '1'}, **env), group='drake', nsteps=24)
# poison builds, same inputs as the never-save runs
run('zH', 'climate-J5-poison', 'climate', 64, dict(HS, dt_write=NOSAVE, resume=1), src=('cH0', 1), group='poison', nsteps=60)
run('zD', 'climate-J5-poison', 'climate', 64, dict(HS, tol=0, dt_write=0.012), group='poison', nsteps=30)
run('zT', 'drake-J6-poison', 'drake', 64, dict(DR, dt_write=NOSAVE), {'WT_TKE': '1'}, group='poison', nsteps=24)
# halo poison builds: same inputs as the plain runs, with saves, exports and a restart; every value, since NaN is lost in a
# comparison and a large number in a maximum of the other sign. hH-X, hT-X: controls, too few rows sent on purpose
for v, bad in (('n', 'nan'), ('p', '1e30'), ('m', '-1e30')):
    B = {'WT_HALO_POISON': bad}
    run(f'hH-{v}', 'climate-J5-halo', 'climate', 64, dict(HS, dt_write=CK, resume=1), dict(B, WT_EXPORT=''), src=('cH0', 1),
        group='halo', nsteps=60)
    run(f'hS-{v}', 'climate-J5-halo', 'climate', 64, dict(SI, dt_write=CK, resume=1), B, src=('cS0', 1), group='halo', nsteps=40)
    run(f'hU-{v}', 'climate-J5-halo', 'climate', 32, dict(HS, max_level=5, dt_write=0.08), B, group='halo', nsteps=40)
    run(f'hT-{v}', 'drake-J6-halo', 'drake', 64, dict(DR, dt_write=DW), dict(B, WT_TKE='1', WT_EXPORT=''), group='halo', nsteps=24)
run('hT-R', 'drake-J6-halo', 'drake', 24, dict(DR, dt_write=DW), {'WT_TKE': '1', 'WT_HALO_POISON': '1e30'}, src=('hT-n', 'first'),
    group='halo')
run('hH-X', 'climate-J5-halo', 'climate', 64, dict(HS, dt_write=NOSAVE, resume=1),
    {'WT_HALO_POISON': '1e30', 'WT_HALO_ROWS': '1 3'}, src=('cH0', 1), group='halo', nsteps=10)
run('hT-X', 'drake-J6-halo', 'drake', 64, dict(DR, dt_write=NOSAVE),
    {'WT_TKE': '1', 'WT_HALO_POISON': '1e30', 'WT_HALO_ROWS': '2 1'}, group='halo', nsteps=10)
# spectra: the program spherical_harmonics on the first checkpoint of dO-A (adaptive J6J7), its velocity replaced by an exact flow
# (WT_FLOW=1); two resolutions, and two task counts
for r, n, l, nl in (('sp6', 16, 6, 280), ('sp6-T', 7, 6, 280), ('sp7', 16, 7, 560)):
    run(r, 'spherical_harmonics-J6', 'spherical_harmonics', n, dict(test_case='drake', max_level=7, zlevels=60, level_fill=l, N=nl),
        {'WT_FLOW': '1'}, src=('dO-A', 'first'), group='spectra')
# valgrind Memcheck: a save, then a restart from it on fewer tasks
run('vC', 'climate-J5', 'climate', 8, dict(HS, dt_write=0.0024, resume=1), src=('cH0', 1), group='valgrind', nsteps=4, vg=True)
run('vC-R', 'climate-J5', 'climate', 4, dict(HS, dt_write=0.0024), src=('vC', 'first'), group='valgrind', nsteps=2, vg=True)
run('vD', 'drake-J6', 'drake', 8, dict(DR, zlevels=12, dt_write=0.01), {'WT_TKE': '1'}, group='valgrind', nsteps=3, vg=True)
run('vD-R', 'drake-J6', 'drake', 4, dict(DR, zlevels=12, dt_write=0.01), {'WT_TKE': '1'}, src=('vD', 'first'),
    group='valgrind', nsteps=2, vg=True)
REFERENCE_RUNS = ['dO-B', 'dT-M', 'mJ5-A', 'L5', 'rS']   # fresh starts only (no generated state); not dense: its thresholds are 0

# ---------------------------------------------------------------------------------------------------------------------
# Execution
# ---------------------------------------------------------------------------------------------------------------------
W = None; A = None; RES = {}; LOCK = threading.Lock()


def sub_inp(template, settings):
    for k, v in settings.items():
        template, c = re.subn(rf'(?m)^({k}[ \t]+)\S+', rf'\g<1>{v}', template)
        if c != 1: raise SystemExit(f'suite.py: {k} not found once in the test_case.in template')
    return template


def ck_files(d):
    return sorted(p for p in d.glob('*_checkpoint_*') if p.is_file())


def first_save(log_text):   # the first checkpoint a run saved during its steps (not a fresh start's checkpoint 0)
    seen = False
    for x in log_text.splitlines():
        if ' cpu = ' in x: seen = True
        m = re.match(r'\s*Saving checkpoint\s+(\d+)', x)
        if m and seen: return int(m.group(1))
    return None


def prepare(r):
    d = W / 'runs' / r['name']
    if d.exists(): shutil.rmtree(d)
    (d).mkdir(parents=True)
    (d / 'grids').symlink_to(A.grids)
    inp = dict(r['inp'], run_id='su')
    if r['src']:
        s, k = r['src']; sd = W / 'runs' / s
        if k == 'first':
            k = first_save((sd / 'run.log').read_text(errors='replace'))
            if k is None: raise RuntimeError(f'{s} wrote no checkpoint')
        f = [p for p in ck_files(sd) if re.search(rf'_checkpoint_{k:04d}\b', p.name)]
        if not f: raise RuntimeError(f'no checkpoint {k} in {s}')
        for p in f: shutil.copy2(p, d / p.name)
        if r['case'] == 'spherical_harmonics': inp['cp_beg'] = inp['cp_end'] = k
        else: inp['resume'] = k
        if 'WT_NSTEPS' not in r['env'] and r['case'] != 'spherical_harmonics':   # a restart runs to the end of its source run
            r['env']['WT_NSTEPS'] = str(len(rows_after_save(s, k)))
    tmpl = 'spherical_harmonics.in' if r['case'] == 'spherical_harmonics' else 'test_case.in'
    tmpl = (W / 'tree' / 'test' / r['case'] / tmpl).read_text()
    (d / 'test_case.in').write_text(sub_inp(tmpl, inp))
    return d


def launch_cmd(r, d):
    exe = str(W / 'bin' / r['exe'])
    cmd = A.launch.format(n=r['n']).split()
    if r['vg']:
        cmd += ['valgrind', '--tool=memcheck', '--xml=yes', f'--xml-file={d}/vg-%p.xml', '--track-origins=yes',
                '--error-limit=no', '--num-callers=30', '--leak-check=no', f'--suppressions={HERE}/valgrind.supp']
    return cmd + [exe, 'test_case.in']


def execute(r):
    d = W / 'runs' / r['name']
    if r['name'] in A.reuse and 'Total cpu time' in (rd(r['name']) or ''):
        with LOCK:
            RES[r['name']] = dict(rc=0, wall=0); print(f'  run {r["name"]:7s} reused from {d}', flush=True)
        return
    try:
        d = prepare(r)
    except Exception as ex:
        with LOCK: RES[r['name']] = dict(rc=-1, wall=0, err=str(ex))
        return
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', GFORTRAN_UNBUFFERED_PRECONNECTED='y')
    for v in [v for v in env if v.startswith('WT_')]: del env[v]   # switches left in the caller's shell
    env.update(r['env'])
    cmd = launch_cmd(r, d)
    (d / 'command.txt').write_text(' '.join(f'{k}={v}' for k, v in sorted(r['env'].items())) + ' ' + ' '.join(cmd) + '\n')
    t0 = time.time()
    with open(d / 'run.log', 'w') as lg:
        rc = subprocess.run(cmd, cwd=d, env=env, stdout=lg, stderr=subprocess.STDOUT).returncode
    with LOCK:
        RES[r['name']] = dict(rc=rc, wall=time.time() - t0)
        print(f'  run {r["name"]:7s} {r["exe"]:18s} n={r["n"]:3d} rc={rc} {time.time() - t0:6.0f} s', flush=True)


def schedule(names):
    pending = list(names); running = {}; free = [A.cores]
    def deps(r): return [r['src'][0]] if r['src'] else []
    while pending or running:
        for nm in list(running):
            if not running[nm].is_alive():
                running.pop(nm).join(); free[0] += RUNS[nm]['n']
        for nm in list(pending):
            r = RUNS[nm]
            dd = deps(r)
            if any(x in pending or x in running for x in dd): continue
            if any(RES.get(x, {}).get('rc', 0) != 0 for x in dd):
                RES[nm] = dict(rc=-1, wall=0, err=f'source run {dd[0]} failed'); pending.remove(nm); continue
            if r['n'] > A.cores: raise SystemExit(f'{nm} needs {r["n"]} tasks, only {A.cores} cores')
            if r['n'] <= free[0]:
                free[0] -= r['n']; pending.remove(nm)
                th = threading.Thread(target=execute, args=(r,)); th.start(); running[nm] = th
        time.sleep(1)


# ---------------------------------------------------------------------------------------------------------------------
# Readings
# ---------------------------------------------------------------------------------------------------------------------
CPU = re.compile(r'cpu\s*=\s*\S+')
BAD = []


def rd(t, f='run.log'):
    p = W / 'runs' / t / f
    return p.read_text(errors='replace') if p.exists() else None


def rows(t):
    lg = rd(t)
    return None if lg is None else [CPU.sub('cpu = X', x) for x in lg.splitlines() if ' cpu = ' in x]


def thr(t):
    x = rd(t, 'thr.txt'); return None if x is None else x.splitlines()


def energy(t, ke=True):   # step and time dropped (a restart counts from 1); KE column dropped unless ke
    x = rd(t, 'energy.txt')
    if x is None: return None
    return [' '.join(l.split()[2 if ke else 3:]) for l in x.splitlines()]


def kes(t):
    x = rd(t, 'energy.txt'); return [] if x is None else [float(l.split()[2]) for l in x.splitlines()]


def nlayers(t):
    L = thr(t) or []
    ks = [l.split()[0] for l in L]
    return ks.index(ks[0], 1) if ks.count(ks[0]) > 1 else max(len(ks), 1)


def nreg(t): return (rd(t) or '').count('Regrid at step')


def rows_after_save(t, k):   # rows of run t after the step that saved checkpoint k
    lg = (rd(t) or '').splitlines(); out = []; seen = False
    for x in lg:
        if re.match(rf'\s*Saving checkpoint\s+{k}\b', x): seen = True; continue
        if seen and ' cpu = ' in x: out.append(CPU.sub('cpu = X', x))
    return out[1:] if out else []   # the first row after the line is the saving step itself


def verdict(label, ok, msg):
    if not ok: BAD.append(label)
    print(f'{label}: ' + ('PASS' if ok else 'FAIL') + ' | ' + ' | '.join(m for m in msg if m), flush=True)


def first_diff(a, b):
    for i, (x, y) in enumerate(zip(a, b)):
        if x != y: return i
    return None if len(a) == len(b) else min(len(a), len(b))


def thr_where(ta, tb, L, step0=0):   # first differing threshold: step, layer, variable
    i = first_diff(ta, tb)
    if i is None: return None
    if i >= min(len(ta), len(tb)): return f'thr.txt lengths {len(ta)}/{len(tb)} lines'
    xa, xb = ta[i].split(), tb[i].split()
    v = next((j for j in range(1, min(len(xa), len(xb))) if xa[j] != xb[j]), None)
    return (f'thr.txt first differs at step {step0 + i // L + 1}, layer {xa[0]}, variable {v}: ' +
            (f'{hexf(xa[v]):.17g} vs {hexf(xb[v]):.17g}' if v else ''))


def hexf(h): return struct.unpack('>d', bytes.fromhex(h))[0]


def row_where(ra, rb, step0=0):
    i = first_diff(ra, rb)
    if i is None: return None
    if i >= min(len(ra), len(rb)): return f'rows {len(ra)}/{len(rb)}'
    return f'row of step {step0 + i + 1} differs: [{ra[i].strip()}] vs [{rb[i].strip()}]'


def raw(p):
    return subprocess.run(['zstd', '-dcq', str(p)], capture_output=True, check=True).stdout if p.name.endswith('.zst') \
        else p.read_bytes()


def by_domain(u, v):   # a checkpoint's Domains one by one (header 3 int64, loads int32, offsets int64, sizes int64)
    hu, hv = struct.unpack_from('<3q', u), struct.unpack_from('<3q', v)
    if hu != hv: return False, f'headers differ {hu} {hv}'
    n = hu[2]; o = 24 + 4 * n
    ou, ov = struct.unpack_from(f'<{n}q', u, o), struct.unpack_from(f'<{n}q', v, o)
    su, sv = struct.unpack_from(f'<{n}q', u, o + 8 * n), struct.unpack_from(f'<{n}q', v, o + 8 * n)
    bad = [g for g in range(n) if su[g] != sv[g] or u[ou[g]:ou[g] + su[g]] != v[ov[g]:ov[g] + sv[g]]]
    tail = u[max(a + s for a, s in zip(ou, su)):] == v[max(a + s for a, s in zip(ov, sv)):]
    if not bad and tail: return True, f'{n} Domains identical one by one (placement differs)'
    return False, (f'{len(bad)} of {n} Domains differ (first: Domain {bad[0]}, record sizes {su[bad[0]]}/{sv[bad[0]]})'
                   if bad else 'bytes after the Domain records differ')


def ck_same(a, b, names=None):   # checkpoints of a == those of b: the same set of files, or names
    ca = {p.name: p for p in ck_files(W / 'runs' / a)}; cb = {p.name: p for p in ck_files(W / 'runs' / b)}
    if names is None:
        if set(ca) != set(cb): return False, f'checkpoints of one run only: {", ".join(sorted(set(ca) ^ set(cb)))}'
        if not new_cks(a): return False, f'{a} wrote no checkpoint to compare'
        names = sorted(ca)
    if not names: return False, 'no checkpoint to compare'
    msg = []
    for k in names:
        if k not in ca or k not in cb: return False, f'{k} missing'
        u, v = raw(ca[k]), raw(cb[k])
        if u == v: continue
        ok, m = by_domain(u, v)
        if not ok: return False, f'checkpoint {k}: {m}'
        msg.append(m)
    return True, f'{len(names)} checkpoints identical' + (f' ({msg[0]})' if msg else '')


def ok_run(t):
    r = RES.get(t)
    if r is None: return False, f'{t} not run'
    if r.get('err'): return False, f'{t}: {r["err"]}'
    lg = rd(t) or ''
    nan = sum(len(re.findall(r'\bnan\b', l, re.I)) for l in lg.splitlines() if 'HALO POISON build' not in l)
    n = len(rows(t) or []); want = nsteps(t); tail = ' / '.join(x.strip() for x in lg.splitlines()[-3:])
    if r['rc'] != 0 or 'Fortran runtime error' in lg or nan or not n:
        return False, f'{t} rc={r["rc"]} NaN={nan} rows={n}: {tail[:200]}'
    if want is not None and n != want: return False, f'{t} made {n} steps, not {want}: {tail[:200]}'
    if 'Total cpu time' not in lg: return False, f'{t} did not reach its end: {tail[:200]}'
    if not thr(t): return False, f'{t} wrote no thresholds (thr.txt)'
    k = RUNS[t]['env'].get('WT_SAVES')
    if k and len(new_cks(t)) < int(k): return False, f'{t} wrote {len(new_cks(t))} checkpoints, not {k}'
    return True, ''


def nsteps(t):   # steps run t had to make: its command line's (a restart's number is known only when it starts)
    m = re.search(r'\bWT_NSTEPS=(\d+)', rd(t, 'command.txt') or '')
    return int(m.group(1)) if m else None


def new_cks(t):   # names of the checkpoints run t wrote: without the one it started from and a fresh start's checkpoint 0
    m = re.search(r'(?m)^resume[ \t]+(-?\d+)', rd(t, 'test_case.in') or '')
    old = max(int(m.group(1)), 0) if m else 0
    return [p.name for p in ck_files(W / 'runs' / t) if not re.search(rf'_checkpoint_{old:04d}\b', p.name)]


def runs_ok(label, *ts):
    for t in ts:
        ok, m = ok_run(t)
        if not ok: verdict(label, False, [m]); return False
    return True


def same(label, a, b, ck=False, ke_rel=1e-12):   # a == b: rows, thresholds, energy (KE to ke_rel), checkpoints
    if not runs_ok(label, a, b): return
    ra, rb = rows(a), rows(b); ta, tb = thr(a), thr(b); L = nlayers(a)
    msg = [f'{len(ra)} steps', f'regrids {nreg(a)}/{nreg(b)}']; ok = True
    w = row_where(ra, rb) or thr_where(ta, tb, L)
    if w: ok = False; msg.append(w)
    ea, eb = energy(a, False), energy(b, False)
    if ea is not None or eb is not None:
        if ea != eb: ok = False; msg.append(f'energy.txt (tke range) first differs at step {(first_diff(ea or [], eb or []) or 0) + 1}')
        dk = max((abs(x - y) / abs(y) for x, y in zip(kes(a), kes(b)) if y), default=0.0)
        msg.append(f'KE max rel diff {dk:.1e}')
        if dk > ke_rel: ok = False
    if ck:
        o, m = ck_same(a, b); ok &= o; msg.append(m)
    verdict(label, ok, msg)


def restart(label, r, a):   # r restarted from a's first save: its rows, thresholds and checkpoints == a's after that save
    if not runs_ok(label, r, a): return
    k = first_save(rd(a))
    if k is None: verdict(label, False, [f'{a} wrote no checkpoint during its steps']); return
    want = rows_after_save(a, k); got = rows(r)
    L = nlayers(a); ta = thr(a); tr = thr(r)
    s0 = len(rows(a)) - len(want)
    msg = [f'restart from checkpoint {k} at step {s0}, {len(got)} steps on {RUNS[r]["n"]} tasks (source {RUNS[a]["n"]})']
    ok = True
    w = row_where(got, want, s0) or thr_where(tr, ta[s0 * L:], L, s0)
    if w: ok = False; msg.append(w)
    # every checkpoint the source run wrote after the save, and no other
    later = [n for n in new_cks(a) if int(re.search(r'_checkpoint_(\d{4})\b', n).group(1)) > k]
    if not later:
        msg.append('no later checkpoint to compare'); ok = False
    elif sorted(later) != sorted(new_cks(r)):
        msg.append(f'checkpoints {sorted(new_cks(r))}, the uninterrupted run wrote {sorted(later)}'); ok = False
    else:
        o, m = ck_same(r, a, later); ok &= o; msg.append(m)
    verdict(label, ok, msg)


def regrid(label, g, b):
    if not runs_ok(label, g, b): return
    if nreg(b) == 0: verdict(label, False, [f'{b} did not regrid: the test does not exercise the regrid']); return
    if nreg(g) != 0: verdict(label, False, [f'{g} regridded although WT_REGRID=0']); return
    same(label, g, b)


def mass(label, m, b, tol):
    if not runs_ok(label, m, b): return
    e = [float(x) for x in re.findall(r'Relative total mass error[^=]*=\s*(\S+)', rd(m))]
    if not e: verdict(label, False, ['no mass error lines']); return
    ra, rb = rows(m), rows(b)
    if len(e) != len(ra): verdict(label, False, [f'{len(e)} mass error lines in {len(ra)} steps (must be one each)']); return
    i = next((j for j, x in enumerate(e) if x != x), max(range(len(e)), key=lambda j: abs(e[j])))
    ok = abs(e[i]) <= tol   # False for NaN
    w = row_where(ra, rb)
    msg = [f'max |relative mass error| {abs(e[i]):.2e} at step {i + 1} of {len(e)} (bound {tol:.0e})']
    if w: ok = False; msg.append('logging the mass changed the run: ' + w)
    verdict(label, ok, msg)


def poison(label, z, s, ck=False):
    ok_z, m = ok_run(z)
    lg = rd(z) or ''
    zx = [x.strip() for x in lg.splitlines() if 'ZXNAN' in x]
    if zx:
        verdict(label, False, [f'{len(zx)} ZXNAN lines (NaN at computed nodes); first: {zx[0]}']); return
    if not ok_z: verdict(label, False, [m]); return
    same(label, z, s, ck)


def halo_control(label, z, s):   # z sends too few halo rows on purpose: it must stop on bad values or differ from run s
    if not runs_ok(label, s): return
    ok_z, m = ok_run(z); lg = rd(z) or ''
    if 'HALO POISON' not in lg: verdict(label, False, ['the run did not write the invalid values']); return
    if not ok_z:   # a stop counts only if the invalid values caused it, not e.g. a launch failure or a full disk
        why = [w for w, x in (('a collapsed layer', r'A layer has collapsed'), ('NaN', r'(?i)\bnan\b'))
               if any(re.search(x, l) for l in lg.splitlines() if 'HALO POISON build' not in l)]
        verdict(label, bool(why), [f'found: the run stopped on {why[0]}' if why else
                                   f'the run stopped, but not on a collapsed layer or NaN ({m})']); return
    a, b = thr(z), thr(s)[:len(thr(z))]
    if a == b: verdict(label, False, ['too few rows were sent and the results are identical'])
    else: verdict(label, True, ['found: the thresholds differ'])


def layout(label, x, a):   # J5_640 run x vs J5 run a: thresholds, dof and minimum relative mass identical each step
    if not runs_ok(label, x, a): return
    ok = True; msg = []
    w = thr_where(thr(x), thr(a), nlayers(a))
    if w: ok = False; msg.append(w)
    def dof(t): return [re.search(r'dof\s*=\s*(\d+)', l).group(1) for l in rows(t)]
    def jx(t): return [re.search(r'Jmax\s*=\s*(\d+)', l).group(1) for l in rows(t)]
    dx, da = dof(x), dof(a)
    i = first_diff(dx, da)
    if i is not None: ok = False; msg.append(f'dof first differs at step {i + 1}: {dx[i:i+1]} vs {da[i:i+1]}')
    mask = lambda t: [re.sub(r'Jmax\s*=\s*\d+', 'Jmax = X', l) for l in rows(t)]
    w = row_where(mask(x), mask(a))
    if w: ok = False; msg.append(w)
    mx, ma = (rd(t, 'mass.txt').splitlines() for t in (x, a))   # the only one that depends on the solution in a dense run
    i = first_diff(mx, ma)
    if i is not None: ok = False; msg.append(f'minimum relative mass first differs at step {i + 1}: {mx[i:i+1]} vs {ma[i:i+1]}')
    if len(ma) != len(da) or len(set(l.split()[1] for l in ma)) < 2: ok = False; msg.append('the minimum relative mass does not vary')
    nj = sum(p != q for p, q in zip(jx(x), jx(a)))
    msg.insert(0, f'{len(da)} steps, thresholds, dof and minimum relative mass ' + ('identical' if ok else 'DIFFER'))
    if nj: msg.append(f'INFO printed Jmax differs at {nj} steps (an allocated empty level; label only)')
    verdict(label, ok, msg)


def vtk_onoff(label, v, a):
    same(label, v, a, ck=True)
    nv = len(list((W / 'runs' / v).glob('*.vt[pu]'))); na = len(list((W / 'runs' / a).glob('*.vt[pu]')))
    if nv == 0 or na != 0:
        BAD.append(label + ' (export)'); print(f'{label} (export): FAIL | VTK files {nv} with export on, {na} with it off')


def halo_vtk(label, v, a):   # both runs export: the export files too
    same(label, v, a, ck=True)
    f = [{p.name: p.read_bytes() for p in (W / 'runs' / t).glob('*.vt[pu]')} for t in (v, a)]
    bad = sorted(n for n in f[0].keys() | f[1].keys() if f[0].get(n) != f[1].get(n))
    verdict(label + ' (export)', bool(f[1]) and not bad, [f'{len(f[1])} VTK files identical' if f[1] and not bad else f'{len(bad)} of {len(f[1])} VTK files differ or are missing: {bad[:3]}'])


# ---- reference results ----------------------------------------------------------------------------------------------
# Tolerances, from the same runs built with gcc 13.2 + netlib LAPACK against references from gcc 16.2 + OpenBLAS
# (bbserv, 23 Dec 2026): thresholds of every variable within 1e-15 relative, except drake's mass thresholds (variable 1:
# norms of the small layer-mass perturbation, which the free-surface solve sets only to its tolerance) within 3.2e-7;
# kinetic energy within 1.2e-10; dof and dt identical. The tke range (the other columns of energy.txt) was not measured
# then: pointwise extremes, given the larger bound 1e-6
TOL = dict(thr=1e-8, thr_mass_drake=1e-5, dof=0.01, dt=1e-6, ke=1e-8, tke=1e-6)


# The flow of the group spectra (harness.py, wt_flow): u = r x grad (psi) + grad (chi) on the unit sphere. Kinetic energy of
# degree l (mean over the sphere), from the components psi_l and chi_l: l (l+1)/2 <psi_l^2 + chi_l^2>. Spectral flux through
# degree l times the radius: - sum_(n <= l) < u_n . N >, N = - vorticity r x u - grad (u^2/2); from degree 6 on it is
# - <u^2/2 div u>, since psi and chi have no degree above 5. Computed by Gauss quadrature, exact for polynomials
EXACT_E = [0.0, 2.448979591836730e-03, 3.574829931972821e-01, 4.698412698412686e-02, 5.442176870748286e-02,
           1.896516182230466e-02]
EXACT_PI = [0.0, 2.374768089053781e-03, -1.672042243470823e-02, -5.620094191522747e-02, 4.474890189176101e-03,
            2.213342213342214e-02]
SPECTRA_TOL = {'sp6': 4e-3, 'sp6-T': 4e-3, 'sp7': 1e-3}   # largest error over all degrees, relative to the largest exact value


def read_spectra(t):   # {(layer, 'u' or 'flux'): column of values, degrees 0, 1, ...}
    out = {}
    with tarfile.open(W / 'runs' / t / 'su_spec.tgz') as z:
        for m in z.getmembers():
            f = re.fullmatch(r'su_\d{4}_(\d{4})_(u|flux)_spec', m.name.split('/')[-1])
            if f: out[int(f[1]), f[2]] = [float(x.split()[1]) for x in z.extractfile(m).read().decode().splitlines()]
    return out


def spectra_run(label, t):   # the results of run t, or None after a FAIL
    r = RES.get(t, dict(rc=-1, err='not run'))
    lg = rd(t) or ''
    if r.get('err') or r['rc'] != 0 or re.search(r'\bnan\b', lg, re.I) or not (W / 'runs' / t / 'su_spec.tgz').exists():
        tail = ' / '.join(x.strip() for x in lg.splitlines()[-3:])
        verdict(label, False, [f'{t} rc={r["rc"]}, no spectra or NaN: {r.get("err") or tail[:200]}']); return None
    s = read_spectra(t); want = {(k, v) for k in range(1, RUNS[t]['inp']['zlevels'] + 1) for v in ('u', 'flux')}
    if set(s) != want: verdict(label, False, [f'{t}: {len(want - set(s))} of {len(want)} spectra missing']); return None
    return s


def spectra_error(s, radius=6371.229e3 / 6):   # largest relative error over layers and degrees: energy spectrum, flux
    e = {}
    for (k, v), x in s.items():
        ex = list(EXACT_E) + [0.0] * len(x) if v == 'u' else [p / radius for p in EXACT_PI + [EXACT_PI[-1]] * len(x)]
        m = max(abs(y) for y in ex)
        for l, y in enumerate(x):
            d = abs(y - ex[l]) / m
            if not d <= e.get(v, (-1.0,))[0]: e[v] = (d, k, l)   # NaN is kept as the largest error
    return e


def spectra_exact(label, coarse, fine):   # both runs within the tolerance, and second-order convergence between them
    msg, ok, err = [], True, {}
    for t in (coarse, fine):
        s = spectra_run(label, t)
        if s is None: return
        err[t] = spectra_error(s)
        for v, name in (('u', 'energy spectrum'), ('flux', 'spectral flux')):
            d, k, l = err[t][v]; good = d <= SPECTRA_TOL[t]; ok &= good
            msg.append(f'level {RUNS[t]["inp"]["level_fill"]} {name}: largest error {d:.1e} (layer {k}, degree {l})'
                       + ('' if good else f' > {SPECTRA_TOL[t]:.0e}'))
    for v in ('u', 'flux'):
        a, b = err[coarse][v][0], err[fine][v][0]
        order = math.log2(a / b) if a > 0 and b > 0 else float('nan')
        ok &= order >= 1.5; msg.append(f'order of convergence {order:.1f} ({v})' + ('' if order >= 1.5 else ' < 1.5'))
    verdict(label, ok, msg)


def spectra_same(label, a, b):   # the same numbers on two task counts
    x, y = spectra_run(label, a), None
    if x is not None: y = spectra_run(label, b)
    if y is None: return
    bad = [q for q in sorted(x) if x[q] != y[q]]
    verdict(label, not bad, [f'{len(x)} spectra identical' if not bad else
                             f'{len(bad)} of {len(x)} spectra differ, first: layer {bad[0][0]}, {bad[0][1]}'])


def store_ref():
    bad = [(t, m) for t in REFERENCE_RUNS for ok, m in (ok_run(t),) if not ok]
    if bad:   # all or none: BUILDINFO names one build for every reference
        for t, m in bad: verdict(f'store reference {t}', False, [m])
        print('no reference result was stored'); return
    REF.mkdir(exist_ok=True)
    for t in REFERENCE_RUNS:
        for f, data in (('rows', rows(t)), ('thr', thr(t)), ('energy', energy(t) if rd(t, 'energy.txt') else None)):
            if data is None: continue
            with gzip.open(REF / f'{t}.{f}.gz', 'wt') as g: g.write('\n'.join(data) + '\n')
    info = subprocess.run(['bash', '-c', f'cat {W}/bin/BUILDINFO 2>/dev/null'], capture_output=True, text=True).stdout
    (REF / 'BUILDINFO').write_text(info + f'stored {time.strftime("%Y-%m-%d %H:%M:%S %Z")} on {os.uname().nodename}\n')
    print(f'reference results stored in {REF}')


def refload(t, f):
    p = REF / f'{t}.{f}.gz'
    return gzip.open(p, 'rt').read().splitlines() if p.exists() else None


def num(l, key):
    m = re.search(key + r'\s*=?\s*([-+0-9.Ee]+)', l); return float(m.group(1)) if m else None


def reference(label, t):
    if not runs_ok(label, t): return
    rr, rt, re_ = refload(t, 'rows'), refload(t, 'thr'), refload(t, 'energy')
    if rr is None: verdict(label, False, [f'no stored reference for {t} in {REF}']); return
    if rt is None: verdict(label, False, [f'no stored thresholds for {t} in {REF}']); return
    ra, ta = rows(t), thr(t); ea = energy(t)
    if (ea is None) != (re_ is None):
        verdict(label, False, ['energy.txt ' + ('has no stored reference' if re_ is None else 'was not written')]); return
    if ra == rr and ta == rt and ea == re_:
        verdict(label, True, [f'{len(ra)} steps bitwise identical to the stored reference']); return
    msg = []; ok = len(ra) == len(rr) and len(ta) == len(rt)
    if not ok:
        verdict(label, False, [f'steps {len(ra)}/{len(rr)}, thr.txt lines {len(ta)}/{len(rt)}']); return
    L = nlayers(t); worst = {}   # variable -> (largest relative difference, where)
    for i, (x, y) in enumerate(zip(ta, rt)):
        for j, (p, q) in enumerate(zip(x.split()[1:], y.split()[1:])):
            fp, fq = hexf(p), hexf(q); d = abs(fp - fq) / max(abs(fq), 1e-300)
            if d != d or d > worst.get(j + 1, (-1.0,))[0]: worst[j + 1] = (d, f'step {i // L + 1}, layer {x.split()[0]}')
            if d != d: break   # NaN: kept, and outside every tolerance
        else: continue
        break
    dd = max(abs(num(x, 'dof') - num(y, 'dof')) / num(y, 'dof') for x, y in zip(ra, rr))
    dt_key = r'dt \[s\]' if t.startswith('d') else r'dt'
    ddt = max(abs(num(x, dt_key) - num(y, dt_key)) / abs(num(y, dt_key)) for x, y in zip(ra, rr))
    tol = {v: TOL['thr_mass_drake'] if v == 1 and RUNS[t]['case'] == 'drake' else TOL['thr'] for v in worst}
    msg.append('thresholds max rel diff by variable ' + ', '.join(
        f'{v}: {d:.1e}' + (f' ({w}) > {tol[v]:.0e}' if not d <= tol[v] else '') for v, (d, w) in sorted(worst.items())))
    msg.append(f'dof max rel diff {dd:.1e}, dt max rel diff {ddt:.1e}')
    ok = all(d <= tol[v] for v, (d, _) in worst.items()) and dd <= TOL['dof'] and ddt <= TOL['dt']
    if re_ is not None:
        xe, ye = ([[float(v) for v in l.split()] for l in e] for e in (ea, re_))
        if [len(l) for l in xe] != [len(l) for l in ye]:
            ok = False; msg.append(f'energy.txt has {len(xe)} lines or other columns than the reference ({len(ye)})')
        else:
            for j, name in enumerate(('KE', 'tke surface min', 'tke surface max', 'tke interior min', 'tke interior max')):
                d = [abs(x[j] - y[j]) / max(abs(y[j]), 1e-300) for x, y in zip(xe, ye)]
                w = next((v for v in d if v != v), max(d, default=0.0)); ok &= w <= TOL['tke' if j else 'ke']
                msg.append(f'{name} max rel diff {w:.1e}')
    msg.insert(0, f'not bitwise; {len(ra)} steps ' + ('within' if ok else 'OUTSIDE') +
               f' tolerances (thresholds {TOL["thr"]:.0e}, drake mass thresholds {TOL["thr_mass_drake"]:.0e}, dof {TOL["dof"]:.0e},'
               f' dt {TOL["dt"]:.0e}, KE {TOL["ke"]:.0e}, tke {TOL["tke"]:.0e})')
    verdict(label, ok, msg)


# ---- valgrind ---------------------------------------------------------------------------------------------------------
MPI_LIBS = ('libmpi', 'libucp', 'libuct', 'libucs', 'libucm', 'libibverbs', 'libmlx5', 'librdmacm', 'libxpmem', 'libfabric',
            'libpmi', 'libhwloc', 'libpsm')


def vg_ours(fr):
    return (fr.findtext('file') or '').endswith('.f90')


def valgrind(label, t):
    """Memcheck XML of every process. Each error is classified by its stack: 'ours' if the innermost frame is a WAVETRISK
    source (FAIL); 'MPI' if a frame below WAVETRISK's first is in an MPI, UCX or InfiniBand library (counted only: their
    internals, MPI_Init and MPI_Finalize included); 'library' if it is in another library called from WAVETRISK (WARN, listed);
    'other' if no frame is ours. Files of processes forked to run zstd (no error, cut at the exec) are skipped."""
    r = RES.get(t)
    if r is None or r.get('err'): verdict(label, False, [f'{t} not run' + (f': {r["err"]}' if r else '')]); return
    files = sorted((W / 'runs' / t).glob('vg-*.xml'))
    if not files: verdict(label, False, [f'no valgrind output (rc {r["rc"]})']); return
    r_tasks = RUNS[t]['n']; ours, lib = {}, {}; nmpi = nother = nproc = nfork = 0
    for p in files:
        try: root = ET.parse(p).getroot()
        except ET.ParseError:
            if '<error>' not in p.read_text(errors='replace'): nfork += 1; continue
            raise
        nproc += 1
        for e in root.iter('error'):
            kind = e.findtext('kind'); st = e.find('stack')
            frs = list(st.iter('frame')) if st is not None else []
            our = [f for f in frs if vg_ours(f)]
            if not our: nother += 1; continue
            f = our[0]; key = (kind, f.findtext('fn'), f'{f.findtext("file")}:{f.findtext("line")}')
            if f is frs[0]: ours[key] = ours.get(key, 0) + 1; continue
            inner = frs[:frs.index(f)]   # the library frames below WAVETRISK's first
            if any((x.findtext('obj') or '').split('/')[-1].startswith(MPI_LIBS) for x in inner): nmpi += 1; continue
            obj = (frs[0].findtext('obj') or '').split('/')[-1]
            key = key + ((frs[0].findtext('fn') or obj),)
            lib[key] = lib.get(key, 0) + 1
    ok = not ours and r['rc'] == 0 and nproc >= r_tasks
    msg = [f'{nproc} processes of {r_tasks} tasks ({nfork} forked for zstd skipped), rc {r["rc"]}: errors in WAVETRISK {sum(ours.values())} '
           f'({len(ours)} sites), in other libraries called from it {sum(lib.values())} ({len(lib)} sites), inside MPI '
           f'{nmpi}, without a WAVETRISK frame {nother}']
    for k, n in sorted(ours.items(), key=lambda x: -x[1])[:8]: msg.append(f'{k[0]} in {k[1]} ({k[2]}) x{n}')
    for k, n in sorted(lib.items(), key=lambda x: -x[1])[:6]: msg.append(f'WARN {k[0]} in {k[3]} called from {k[1]} ({k[2]}) x{n}')
    verdict(label, ok, msg)


# ---------------------------------------------------------------------------------------------------------------------
TESTS = {
    'climate': [
        ('climate HS J5J7: 24 tasks == 64 tasks (rows, thresholds, checkpoints)', same, ('cH-T', 'cH-A'), dict(ck=True)),
        ('climate HS J5J7: saves (and restarts) == no saves', same, ('cH-A', 'cH-B'), {}),
        ('climate HS J5J7: restart on 16 tasks == uninterrupted run', restart, ('cH-R', 'cH-A'), {}),
        ('climate HS J5J7: VTK export on == off', vtk_onoff, ('cH-V', 'cH-A'), {}),
        ('climate HS J5J7: no regrid == regrid', regrid, ('cH-G', 'cH-B'), {}),
        ('climate HS J5J7: mass conservation', mass, ('cH-M', 'cH-B', 1e-12), {}),
        ('climate Simple J5J7: 24 tasks == 64 tasks', same, ('cS-T', 'cS-A'), dict(ck=True)),
        ('climate Simple J5J7: saves == no saves', same, ('cS-A', 'cS-B'), {}),
        ('climate Simple J5J7: restart on 16 tasks == uninterrupted run', restart, ('cS-R', 'cS-A'), {})],
    'minimal': [
        ('minimal J5: restart on 12 tasks == uninterrupted run on 32', restart, ('mJ5-R', 'mJ5-A'), {}),
        ('minimal dense J5J7 (tol 0): restart on 24 tasks == run on 64', restart, ('mD-R', 'mD-A'), {}),
        ('minimal dense J5J7 (tol 0), param_J5_640: restart on 40 tasks == run on 64', restart, ('mDx-R', 'mDx-A'), {})],
    'layout': [
        ('layout HS J5J7 fresh, 300 steps: param_J5_640 == param_J5', layout, ('L640', 'L5'), {}),
        ('layout dense J5J7: param_J5_640 == param_J5', layout, ('mDx-A', 'mD-A'), {})],
    'drake': [x for f, k in (('dO', 'off'), ('dT', 'on')) for x in (
        (f'drake TKE {k}: 40 tasks == 64 tasks', same, (f'{f}-T', f'{f}-A'), dict(ck=True)),
        (f'drake TKE {k}: saves == no saves', same, (f'{f}-A', f'{f}-B'), {}),
        (f'drake TKE {k}: restart on 24 tasks == uninterrupted run', restart, (f'{f}-R', f'{f}-A'), {}))] + [
        ('drake TKE on: VTK export on == off', vtk_onoff, ('dT-V', 'dT-A'), {}),
        ('drake TKE on: no regrid == regrid', regrid, ('dT-G', 'dT-B'), {}),
        ('drake TKE on: mass conservation', mass, ('dT-M', 'dT-B', 1e-12), {})],
    'poison': [
        ('poison climate HS J5J7 (day-1 state)', poison, ('zH', 'cH-B'), {}),
        ('poison climate dense J5J7 (checkpoints: the thresholds are 0)', poison, ('zD', 'mD-A'), dict(ck=True)),
        ('poison drake TKE on', poison, ('zT', 'dT-B'), {})],
    'halo': [x for v, bad in (('n', 'NaN'), ('p', '1e30'), ('m', '-1e30')) for x in (
        (f'halo {bad} climate HS J5J7 (day-1 state), saves and exports', halo_vtk, (f'hH-{v}', 'cH-V'), {}),
        (f'halo {bad} climate Simple J5J7 (day-1 state), saves', same, (f'hS-{v}', 'cS-A'), dict(ck=True)),
        (f'halo {bad} climate HS J5 uniform, saves', same, (f'hU-{v}', 'mJ5-A'), dict(ck=True)),
        (f'halo {bad} drake TKE on, saves and exports', halo_vtk, (f'hT-{v}', 'dT-V'), {}))] + [
        ('halo 1e30 drake TKE on: restart on 24 tasks == uninterrupted run', restart, ('hT-R', 'dT-A'), {}),
        ('halo control climate: one row too few is found', halo_control, ('hH-X', 'cH-B'), {}),
        ('halo control drake: one row too few is found', halo_control, ('hT-X', 'dT-B'), {})],
    'spectra': [
        ('spectra of an exact flow, 60 layers, levels 6 and 7', spectra_exact, ('sp6', 'sp7'), {}),
        ('spectra of an exact flow: 7 tasks == 16 tasks', spectra_same, ('sp6-T', 'sp6'), {})],
    'reference': [(f'reference {t}', reference, (t,), {}) for t in REFERENCE_RUNS],
    'valgrind': [('valgrind climate HS J5J7, 8 tasks, save', valgrind, ('vC',), {}),
                 ('valgrind climate HS J5J7, restart on 4 tasks', valgrind, ('vC-R',), {}),
                 ('valgrind drake TKE on, 12 layers, 8 tasks, save', valgrind, ('vD',), {}),
                 ('valgrind drake TKE on, restart on 4 tasks', valgrind, ('vD-R',), {})],
}
DEFAULT = ['climate', 'minimal', 'layout', 'drake', 'poison', 'halo', 'spectra', 'reference']


def needed(groups):   # runs the groups' tests read, and their sources
    want = set()
    for g in groups:
        for _, fn, args, _ in TESTS[g]:
            want |= {a for a in args if isinstance(a, str) and a in RUNS}
    if 'reference' in groups: want |= set(REFERENCE_RUNS)
    todo = set(); stack = list(want)
    while stack:
        t = stack.pop()
        if t in todo: continue
        todo.add(t)
        if RUNS[t]['src']: stack.append(RUNS[t]['src'][0])
    return [t for t in RUNS if t in todo]


def slurm_cores():   # cores of the allocation: SLURM_JOB_CPUS_PER_NODE, e.g. '64(x2)' or '64,32'
    s = os.environ.get('SLURM_JOB_CPUS_PER_NODE')
    if not s: return None
    n = 0
    for part in s.split(','):
        m = re.match(r'(\d+)(?:\(x(\d+)\))?', part); n += int(m.group(1)) * int(m.group(2) or 1)
    return n


def main():
    global W, A
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--work', default='suite-work', help='work directory (build.sh output; runs go to WORK/runs)')
    ap.add_argument('--groups', default=','.join(DEFAULT), help='comma-separated groups (default: %(default)s)')
    ap.add_argument('--cores', type=int, default=slurm_cores() or os.cpu_count(),
                    help='cores to use at once (default: the Slurm allocation\'s, else this machine\'s)')
    ap.add_argument('--launch', default=None, help="MPI launch template with {n} (default: srun under Slurm, else mpirun)")
    ap.add_argument('--grids', default=None, help='directory of the grid files (default: WORK/grids from build.sh)')
    ap.add_argument('--store-ref', action='store_true', help='store the reference runs\' results in test/suite/ref')
    ap.add_argument('--reuse', default='', help='comma-separated runs to reuse if WORK/runs holds a finished one (e.g. cH0)')
    ap.add_argument('--analyse-only', action='store_true', help='do not run; read the runs already in WORK/runs')
    A = ap.parse_args()
    W = Path(A.work).resolve(); A.grids = Path(A.grids).resolve() if A.grids else W / 'grids'
    if A.launch is None:
        A.launch = ('srun --exact --kill-on-bad-exit=1 -n {n} -c1 --cpu-bind=cores --distribution=block:cyclic'
                    if os.environ.get('SLURM_JOB_ID') else 'mpirun -n {n}')
    groups = [g for g in A.groups.split(',') if g]; A.reuse = set(A.reuse.split(','))
    if not groups: raise SystemExit(f'no group given; groups: {", ".join(TESTS)}')
    for g in groups:
        if g not in TESTS: raise SystemExit(f'unknown group {g}; groups: {", ".join(TESTS)}')
    names = needed(groups)
    print(f'WAVETRISK test suite {time.strftime("%Y-%m-%d %H:%M:%S %Z")} on {os.uname().nodename}: groups {", ".join(groups)}')
    print((W / 'bin' / 'BUILDINFO').read_text().rstrip() if (W / 'bin' / 'BUILDINFO').exists() else 'no BUILDINFO')
    t0 = time.time()
    if A.analyse_only:
        for t in names:
            lg = rd(t); done = lg and 'Total cpu time' in lg or (W / 'runs' / t / 'su_spec.tgz').exists()
            RES[t] = dict(rc=0 if done else 1, wall=0)
    else:
        print(f'{len(names)} runs on up to {A.cores} cores: {" ".join(names)}', flush=True)
        schedule(names)
    print(f'runs done in {time.time() - t0:.0f} s\n')
    for g in groups:
        print(f'== {g}')
        if g == 'reference' and A.store_ref:
            print('reference results are being stored by this run: not compared'); continue
        for label, fn, args, kw in TESTS[g]:
            try: fn(label, *args, **kw)
            except Exception as ex: verdict(label, False, [f'suite error {type(ex).__name__}: {ex}'])
    if A.store_ref: store_ref()
    print('\nSUITE ' + ('PASS' if not BAD else f'FAIL ({len(BAD)}): ' + '; '.join(BAD)))
    sys.exit(0 if not BAD else 1)


if __name__ == '__main__':
    main()
