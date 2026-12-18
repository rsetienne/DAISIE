#!/bin/bash
# Runs the whole chain, one step after the other, WITHOUT Slurm on one computer (the same scripts as the Slurm jobs).  For a test of the
# scripts with the trial sizes, or for a small model:
#   NO_MODULES=1 DAISIE_LIB=/path/to/R/library PYTHON=/path/to/python bash run_local.sh [trial|production]
set -e
cd "$(dirname "$0")"; export MODE=${1:-trial} NO_MODULES=${NO_MODULES:-1}; source ./config.sh
export SLURM_SUBMIT_DIR=$PWD; mkdir -p logs $RUN/pools
for t in $(seq 0 $N_TASKS); do SLURM_ARRAY_TASK_ID=$t bash nn_sim.sh; done
bash nn_merge.sh
for k in $(seq 0 $((N_MEMBERS - 1))); do SLURM_ARRAY_TASK_ID=$k bash nn_train.sh; done
bash nn_validate.sh
echo "ALL DONE $(date)"
