#!/bin/bash
# Step 1: simulate archipelagos.  One array task = one pool file.  Tasks 0..N_TASKS-1: training archipelagos; task N_TASKS: the held-out
# check archipelagos.  submit_nn.sh submits it (sbatch --array=0-400 nn_sim.sh in production).  A finished task is skipped, so resubmitting the whole
# array only redoes the missing tasks.
#SBATCH --job-name=DAsim
#SBATCH --time=06:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_sim_%A_%a.out
set -e
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
t=${SLURM_ARRAY_TASK_ID:?this script is an array task}
if [ "$t" -ge "$N_TASKS" ]; then n=$N_CHECK; else n=$N_PER_TASK; fi
mkdir -p $RUN/pools; out=$RUN/pools/pool_$(printf %03d "$t").rds
if [ -s "$out" ]; then echo "$out exists: nothing to do"; exit 0; fi
seed0=$(( SEED_BASE + t * SEEDS_PER_TASK ))
echo "task $t (layout $LAYOUT_NAME) on $(hostname): $n archipelagos, seeds from $seed0, started $(date)"
Rscript sim_task.R $n $seed0 "$out.tmp" $SEEDS_PER_TASK
mv "$out.tmp" "$out"
echo "finished $(date)"
