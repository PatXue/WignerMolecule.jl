#!/usr/bin/env bash
#SBATCH --job-name=dimer-melt
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --output=out/slurm-%A_%a.txt
# One task of melt.jl per array element.  Submit with slurm_submit.sh.
# module load julia            # <- adapt to your cluster
cd "$SLURM_SUBMIT_DIR"
export SHARD=$SLURM_ARRAY_TASK_ID
export JULIA_NUM_THREADS=1
julia --startup-file=no melt.jl run
