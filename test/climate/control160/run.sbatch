#!/bin/bash
#SBATCH --job-name=shared-control160
#SBATCH --partition=bb
#SBATCH --nodes=5
#SBATCH --ntasks-per-node=64
#SBATCH --ntasks-per-core=1
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=00:10:00
set -euo pipefail
umask 077
module purge
module load gcc/13.2.0-gcc-11.4.1 mvapich/4.0-gcc-13.2.0 netlib-lapack/3.11.0-gcc-13.2.0 netcdf-fortran/4.6.1-gcc-13.2.0 python-venv/1.0-gcc-13.2.0
export PYTHONDONTWRITEBYTECODE=1 SLURM_EXPORT_ENV=ALL
cd "$SLURM_SUBMIT_DIR"
mkdir "attempt-$SLURM_JOB_ID"
cd "attempt-$SLURM_JOB_ID"
mkdir source
tar -xzf ../wt-shared-control-source.tar.gz -C source
module -t list > toolchain.log 2>&1
mpifort -show >> toolchain.log
python3 -B ../qualify.py
