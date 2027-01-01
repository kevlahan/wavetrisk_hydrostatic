#!/bin/bash
# WAVETRISK standard test suite on a Slurm cluster (example for bbserv: 2 nodes of 64 cores).
#   sbatch -J SU-suite -N2 --exclusive -t 1:00:00 -o suite-%j.out test/suite/suite.sbatch [WORK] [GROUPS] [suite.py options]
# Builds (test/suite/build.sh), then runs the suite (test/suite/suite.py) inside the allocation; the verdict is the last
# line of the output (SUITE PASS or SUITE FAIL). Submit from the top of the tree. Valgrind (slow) is a separate job:
#   sbatch -J SU-valgrind -N1 --exclusive -t 1:00:00 -o valgrind-%j.out test/suite/suite.sbatch WORK valgrind
# (on bbserv: a Zen 3 node, -x bb13; WORK must already hold the builds and the day-1 run cH0, made by the first job).
set -u
# SU_MODULES replaces the module list, e.g. another compiler to check a new installation against the stored references
module --force purge; module load ${SU_MODULES:-spack/1.2 gcc/16.2.0 mvapich/4.1 openblas netcdf-fortran shtools}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for v in SLURM_CPUS_PER_TASK SLURM_NTASKS_PER_NODE SLURM_TASKS_PER_NODE SLURM_CPU_BIND SLURM_CPU_BIND_LIST \
         SLURM_CPU_BIND_TYPE SLURM_DISTRIBUTION; do unset $v || true; done
T=${SLURM_SUBMIT_DIR:-$PWD}; WORK=${1:-$T/suite-work}; SGROUPS=${2:-}; shift $(( $# < 2 ? $# : 2 ))   # the rest: suite.py options
if [ "$SGROUPS" != valgrind ]; then
  bash "$T/test/suite/build.sh" "$WORK" 16 || { echo 'SUITE FAIL: build'; exit 1; }
fi
python3 -B "$T/test/suite/suite.py" --work "$WORK" ${SGROUPS:+--groups $SGROUPS} \
  $([ "$SGROUPS" = valgrind ] && echo --reuse cH0) "$@"
