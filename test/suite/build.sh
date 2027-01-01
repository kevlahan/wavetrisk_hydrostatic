#!/bin/bash
# WAVETRISK standard test suite: builds. usage: test/suite/build.sh WORK [JOBS]
# Copies this tree's src, test, tools and Makefile (as they are on disk, uncommitted changes included) to WORK/tree,
# applies the suite's test-only harness (test/suite/harness.py) to that copy, and builds, each configuration in its own
# copy and all at once, the executables the suite runs:
#   WORK/bin/drake-J6           drake,   PARAM=param_J6
#   WORK/bin/climate-J5         climate, PARAM=param_J5
#   WORK/bin/climate-J5_640     climate, PARAM=param_J5_640
#   WORK/bin/drake-J6-poison    drake,   PARAM=param_J6, ZERO_POISON=true
#   WORK/bin/climate-J5-poison  climate, PARAM=param_J5, ZERO_POISON=true
#   WORK/bin/drake-J6-halo      drake,   PARAM=param_J6, HALO_POISON=true
#   WORK/bin/climate-J5-halo    climate, PARAM=param_J5, HALO_POISON=true
#   WORK/bin/spherical_harmonics-J6  spherical_harmonics, PARAM=param_J6; without SHTOOLS it is SKIPPED, and the group
#                               spectra then fails if it is run
# All with the default optimized build (DEBUG=false). The grids (data/grids.tar.xz) are unpacked to WORK/grids unless
# that directory exists. WORK/bin/BUILDINFO records the tree, the compiler and the executables' checksums.
# The repository is never modified. Load the compiler and MPI modules first (manual, section 1).
set -u
here=$(cd "$(dirname "$0")" && pwd); repo=$(cd "$here/../.." && pwd)
[ $# -ge 1 ] || { echo "usage: $0 WORK [JOBS]"; exit 2; }
W=$(mkdir -p "$1" && cd "$1" && pwd); J=${2:-8}
rm -rf "$W/tree" "$W"/build-* "$W/bin"; mkdir -p "$W/tree" "$W/bin"
( cd "$repo" && tar cf - --exclude='build' --exclude='bin' src test tools Makefile ) | tar xf - -C "$W/tree" || exit 3
python3 -B "$here/harness.py" "$W/tree" || { echo "BUILD FAILED: harness"; exit 4; }
if [ ! -d "$W/grids" ]; then
  tar xJf "$repo/data/grids.tar.xz" -C "$W" 2> "$W/grids-tar.err" || { cat "$W/grids-tar.err"; echo "BUILD FAILED: grids"; exit 5; }
fi

one() { # case param check (plain, poison: ZERO_POISON, halo: HALO_POISON)
  local x=; [ $3 = plain ] || x=-$3
  local tag=$1-$2$x d=$W/build-$1-$2$x opt=
  case $3 in poison) opt=ZERO_POISON=true;; halo) opt=HALO_POISON=true;; esac
  cp -a "$W/tree" "$d"
  ( cd "$d" && make -j$J TEST_CASE=$1 PARAM=param_$2 DEBUG=false $opt > build.log 2>&1 ) || {
    [ $1 = spherical_harmonics ] && grep -qi 'shtools.*no such file\|cannot find -lSHTOOLS\|library.*SHTOOLS.*not found' "$d/build.log" && {
      echo "BUILD $tag SKIPPED: SHTOOLS not found (the group spectra needs it)"; return 0; }
    echo "BUILD $tag FAILED (log $d/build.log):"; grep -m5 -B2 -A6 -i 'error' "$d/build.log"; return 1; }
  local exe=$d/build/$1-param_$2-false$x/$1
  grep -q -- '-ffp-contract=off' "$d/build.log" && ! grep -q -- '-O3' "$d/build.log" || {
    echo "BUILD $tag FLAGS: -ffp-contract=off missing or -O3 present"; return 1; }
  cp -p "$exe" "$W/bin/$tag" || { echo "BUILD $tag FAILED: cannot copy $exe"; return 1; }
  local sum; sum=$(sha256sum "$W/bin/$tag" 2>/dev/null || shasum -a 256 "$W/bin/$tag")
  echo "BUILD $tag ok ${sum:0:12}"
}
t0=$(date +%s)
for c in "drake J6 plain" "climate J5 plain" "climate J5_640 plain" "drake J6 poison" "climate J5 poison" \
         "drake J6 halo" "climate J5 halo" "spherical_harmonics J6 plain"; do
  one $c > "$W/build-$(echo $c | tr ' ' -).out" 2>&1 &
done
wait
cat "$W"/build-*.out
{
  echo "tree $repo: $(cd "$repo" && git describe --always --dirty --abbrev=12 2>/dev/null || cat COMMIT 2>/dev/null || echo 'not a git tree')"
  echo "compiler $(mpif90 --version 2>/dev/null | head -1); mpi $(mpif90 -show 2>/dev/null | cut -c1-120)"
  echo "built $(date '+%F %T %Z') on $(hostname) in $(( $(date +%s) - t0 )) s"
  grep -h '^BUILD' "$W"/build-*.out
} > "$W/bin/BUILDINFO"
cat "$W/bin/BUILDINFO"
! grep -q 'FAILED\|FLAGS' "$W"/build-*.out && [ "$(cat "$W"/build-*.out | grep -c '^BUILD .* ok \|SKIPPED')" -eq 8 ]
