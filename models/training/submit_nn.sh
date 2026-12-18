#!/bin/bash
# Submits the whole DAISIE_A_NN chain for the layout of layout_def.R, with job dependencies:
#   simulation (array) -> merge -> training (array of members) -> validation
#   bash submit_nn.sh trial          tiny sizes, folder trial/ (run this first and look at the result)
#   bash submit_nn.sh production     the real run, folder run/
# Run it from this folder, on /scratch.  A step starts only if the step before it has finished WITHOUT error (afterok).
# Submitting again after a failure (or after a member paused at the time limit of its job) is safe: finished pool files and finished members are
# skipped, and a paused member continues after its last finished pass.
set -e
cd "$(dirname "$0")"
export MODE=${1:-trial}; source ./config.sh
if command -v squeue > /dev/null 2>&1 && [ -z "$FORCE" ]; then
  nq=$(squeue --me -h -o %j 2>/dev/null | grep -cE '^DA(sim|merge|train|val)_' || true)
  if [ "$nq" -gt 0 ]; then
    echo "STOP: $nq job(s) of a DAISIE_A_NN run are still in the queue (look with: squeue --me)."
    echo "Submitting again would start a second chain that writes into the same folder. Wait until they have finished, or cancel them: bash cancel_nn.sh"
    echo "Only if you are sure:  FORCE=1 bash submit_nn.sh $MODE"; exit 1
  fi
fi
if [ ! -d $RUN ] && [ -d logs ] && [ -n "$(ls -A logs 2>/dev/null)" ]; then mv logs logs_before_$(date +%Y%m%d_%H%M%S); echo "the logs of earlier runs were moved to logs_before_*"; fi
mkdir -p logs $RUN
ex="--export=ALL,MODE=$MODE,R_MODULE=$R_MODULE,PY_MODULE=$PY_MODULE,DAISIE_LIB=$DAISIE_LIB"
thr=""; [ "${SIM_THROTTLE:-0}" -gt 0 ] && thr="%$SIM_THROTTLE"
js=$(sbatch --parsable --array=0-$N_TASKS$thr --time=$T_SIM --mem=$MEM_SIM $ex --job-name=DAsim_$LAYOUT_NAME nn_sim.sh)
jm=$(sbatch --parsable --dependency=afterok:$js --time=$T_MERGE --mem=$MEM_MERGE $ex --job-name=DAmerge_$LAYOUT_NAME nn_merge.sh)
jt=$(sbatch --parsable --dependency=afterok:$jm --array=0-$((N_MEMBERS - 1)) --time=$T_TRAIN --mem=$MEM_TRAIN --cpus-per-task=$CPUS_TRAIN $ex --job-name=DAtrain_$LAYOUT_NAME nn_train.sh)
jx=$(sbatch --parsable --dependency=afterok:$jt --time=$T_VAL $ex --job-name=DAval_$LAYOUT_NAME nn_validate.sh)
echo "layout $LAYOUT_NAME: simulation $js -> merge $jm -> training $jt -> validation $jx"
echo "follow with:  squeue --me      and      bash status_nn.sh $MODE"
