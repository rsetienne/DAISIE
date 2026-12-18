#!/bin/bash
# What is done so far:  bash status_nn.sh [trial|production]
cd "$(dirname "$0")"; export MODE=${1:-production}; source ./config.sh
np=$(ls $RUN/pools/pool_*.rds 2>/dev/null | wc -l || true); nm=$(ls -d $RUN/models/member* 2>/dev/null | wc -l || true)
nd=$(grep -l '"finished": true' $RUN/models/member*/history.json 2>/dev/null | wc -l || true)
npz=$(grep -l '"paused": true' $RUN/models/member*/history.json 2>/dev/null | wc -l || true)
echo "layout $LAYOUT_NAME ($MODE): pools $np of $((N_TASKS + 1)); merged data: $([ -f $RUN/data/dims.txt ] && cat $RUN/data/dims.txt || echo no); members started $nm, finished $nd of $N_MEMBERS (paused at a time limit: $npz); validation: $([ -f $RUN/val_val.rds ] && echo done || echo no)"
echo "(\"no\" means: not finished yet.)"
echo "--- jobs in the queue:"
if command -v squeue > /dev/null 2>&1; then squeue --me -h -o "%i %j %T %M %R" 2>/dev/null | sort -k2,2 -k1,1 | head -60; else echo "(squeue not found here)"; fi
echo "--- last line of the newest training logs:"
for f in $(ls -t logs/nn_train_*.out 2>/dev/null | head -$N_MEMBERS); do echo "$(basename $f): $(grep -E 'pass [0-9]+:|stopped by' $f | tail -n 1 | cut -c1-150)"; done
