#!/bin/bash
# Step 4: build the model file with R, check R against PyTorch, and score the held-out check archipelagos:  sbatch nn_validate.sh
# Result: DAISIE_A_NN_<layout>_<mode>.rds (the model file), $RUN/val_val.rds (all results), $RUN/val.log, $RUN/val_figures.pdf
#SBATCH --job-name=DAval
#SBATCH --time=03:00:00
#SBATCH --mem=12G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/nn_val_%j.out
set -eo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"; source ./config.sh; load_r
nm=$(grep -l '"finished": true' $RUN/models/member*/history.json 2>/dev/null | wc -l || true); echo "finished members: $nm (expected $N_MEMBERS)"
if [ "$nm" -ne "$N_MEMBERS" ]; then
  np=$(grep -l '"paused": true' $RUN/models/member*/history.json 2>/dev/null | wc -l || true)
  echo "ERROR: not all members have finished ($np paused at the time limit of their job). Cancel the jobs that still wait (bash cancel_nn.sh) and run"
  echo "       bash submit_nn.sh $MODE   again: finished steps are skipped and a paused member continues after its last finished pass."; exit 1
fi
nt=$(grep -l '"stopped_by": "time limit"' $RUN/models/member*/history.json 2>/dev/null | wc -l || true)
[ "$nt" -eq 0 ] || echo "WARNING: $nt member(s) stopped at the time limit before the learning rate reached zero (see history.json)"
Rscript check_r_vs_torch.R $RUN/models 2>&1 | tee $RUN/check_r_vs_torch.log
Rscript validate.R $RUN/data $RUN/models $RUN/val $NDRAWS 2>&1 | tee $RUN/val.log
cp $RUN/val_model.rds DAISIE_A_NN_${LAYOUT_NAME}_$MODE.rds
echo "model file: DAISIE_A_NN_${LAYOUT_NAME}_$MODE.rds"; echo "finished $(date)"
