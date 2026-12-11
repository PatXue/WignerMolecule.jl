#!/usr/bin/env bash
# Submit melt.jl as a Slurm job array: one array element per task, each a
# single-core, single-process Carlo job (no MPI).  With enough free cores the
# whole set finishes in roughly one task's walltime (~35-45 min at L=48).
#
#   ./slurm_submit.sh                 full run
#   QUICK=1 ./slurm_submit.sh         50k+50k sweeps
#   LS="48 72" ./slurm_submit.sh      add a finite-size check (L=72 tasks ~2.3x slower)
#   EXTRA="--partition=xxx --account=yyy" ./slurm_submit.sh
#
# Edit the `module load` line in slurm_task.sh for your cluster.
# Afterwards:  python3 analyze_melt.py out
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p out
echo "== precompiling on the login node"
julia --startup-file=no -e 'import Pkg; Pkg.activate(".."); Pkg.instantiate(); using WignerMolecule, Carlo'
N=$(julia --startup-file=no melt.jl count)
echo "== submitting $N array tasks"
# Walltime per element: generous for L=48 (raise for L=72).
sbatch ${EXTRA:-} --array=1-"$N" --time="${WALL:-03:00:00}" \
    --export=ALL,NSHARDS="$N" slurm_task.sh
