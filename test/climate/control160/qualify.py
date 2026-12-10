"""Build the audited climate control and compare its 40 steps with job 56924."""
import json
import math
import os
from pathlib import Path
import shutil
import statistics
import subprocess
import sys

ROOT = Path.cwd()
SOURCE = ROOT / 'source'
RUN = ROOT / 'run'
ARCHIVES = Path(__file__).resolve().parent / 'inputs'
KIT = ARCHIVES / 'adaptive-mode1-Gdrv1nz6/kit'
MATCHED = ARCHIVES / 'legacy-native-40.BimVyK/bb07-11.4Jd6SO/kit'
FIXTURE = ARCHIVES / 'legacy-rhs-bounded/attempt-56924'
BINARY = ARCHIVES / 'legacy-area-l2-sweep-repeat.lTeWTTr7/attempt-56902/binary.json'
sys.path[:0] = [str(MATCHED), str(KIT)]
import check
import timing
from build_environment313 import controlled_environment


def save(name, value):
    (ROOT / name).write_text(json.dumps(value, indent=2) + '\n')


def build():
    expected = json.loads(BINARY.read_text())
    subprocess.run(['bash', KIT / 'prepare_physics_dependencies.sh', SOURCE], check=True)
    (SOURCE / 'flags.mk').write_text('FFLAGS += -ffp-contract=off\n')
    with controlled_environment(KIT, ROOT), (ROOT / 'build.log').open('x') as log:
        subprocess.run(expected['flags'], cwd=SOURCE, stdout=log, stderr=subprocess.STDOUT, check=True)
    exe = SOURCE / 'bin/climate'
    deps = subprocess.check_output(['ldd', exe], text=True)
    (ROOT / 'ldd.log').write_text(deps)
    libraries = {}
    for line in deps.splitlines():
        if ' => /' in line:
            name, _, path, *_ = line.split()
            libraries[name] = check.digest(Path(path))
    objects = {p.name: check.digest(p) for p in (SOURCE / 'src/physics/simple_physics/phyparam/obj').glob('*.o')}
    check.require(objects == expected['physics_objects'], 'Simple Physics object mismatch')
    check.require(libraries == {k: v['sha256'] for k, v in expected['libraries'].items()}, 'library mismatch')
    save('build.json', dict(flags=expected['flags'], executable_sha256=check.digest(exe), libraries=libraries,
                            physics_objects=objects))


def run_control():
    RUN.mkdir()
    inputs = FIXTURE / 'native-control'
    for name, checksum in (check.INPUTS | {timing.GRID: timing.GRID_HASH}).items():
        dest = RUN / name
        dest.parent.mkdir(exist_ok=True)
        shutil.copy2(inputs / name, dest)
        check.require(check.digest(dest) == checksum, f'input mismatch for {name}')
    hosts = subprocess.check_output(['scontrol', 'show', 'hostnames', os.environ['SLURM_JOB_NODELIST']],
                                    text=True).split()
    check.require(len(hosts) == 5, 'expected five hosts')
    rows = json.loads((MATCHED / 'source/native-placement.json').read_text())['160']
    for rank, row in enumerate(rows):
        row['host'] = hosts[rank // 32]
    (SOURCE / 'native-placement.json').write_text(json.dumps({'160': rows}))
    check.NODES = ','.join(hosts)
    check.launch(SOURCE, RUN, False, False, timing=True, limit=240)


def verify():
    archive = FIXTURE / 'native-frozen-b'
    placement, _ = check.binding(SOURCE, RUN, 160)
    hashes = {name: check.same(archive, RUN, name) for name in timing.GOLD}
    check.require(hashes == timing.GOLD, 'archived thresholds or checkpoint changed')
    maxima = [(0.0, -1)] * 40
    startups = []
    for rank in range(160):
        states, _, startup = timing.trajectory(RUN, rank, check_support=False)
        frozen, _, _ = timing.trajectory(archive, rank, check_support=False)
        check.require(states == frozen, f'work or trajectory mismatch at Domain {rank}')
        check.require(math.isfinite(startup) and startup > 0, f'invalid startup on rank {rank}')
        startups.append(startup)
        name = f'flux-969-rank-{rank}.txt'
        check.require(check.rows(RUN / name) == check.rows(archive / name), f'flux work mismatch at {rank}')
        lines = (RUN / f'control-rank-{rank}.txt').read_text().splitlines()
        for step, line in enumerate(lines[3::2]):
            elapsed = float(line.split()[1])
            check.require(math.isfinite(elapsed) and elapsed > 0, f'invalid step clock on rank {rank}')
            if elapsed > maxima[step][0]:
                maxima[step] = elapsed, rank
    steps = [dict(step=i, seconds=t, last_rank=r, remap=i in timing.REMAP_STEPS)
             for i, (t, r) in enumerate(maxima, 1)]
    halves = []
    for first, last in timing.LATE_HALVES:
        window = steps[first-1:last]
        halves.append(dict(first=first, last=last, mean_ms=1000*statistics.mean(s['seconds'] for s in window),
                           ordinary_ms=1000*statistics.mean(s['seconds'] for s in window if not s['remap']),
                           remap_ms=1000*statistics.mean(s['seconds'] for s in window if s['remap'])))
    save('qualification.json', dict(status='passed', reference_job=56924, domain_states=160*41,
                                    placement=placement, hashes=hashes, remaps=timing.REMAP_STEPS,
                                    startup_max_seconds=max(startups), halves=halves, steps=steps))


if __name__ == '__main__':
    build()
    run_control()
    verify()
