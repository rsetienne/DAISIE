#!/bin/bash
# Step 2: merge the pool files into the binary training files (memory-light).  submit_nn.sh submits it after the simulation tasks.
#SBATCH --job-name=DAmerge
#SBATCH --time=01:00:00
#SBATCH --mem=16G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_merge_%j.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
Rscript merge_stream.R $RUN/pools $RUN/data $N_TASKS
echo "finished $(date)"
