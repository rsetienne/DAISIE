#!/bin/bash
# Cancels ALL jobs of a DAISIE_A_NN run that are still in the queue (their names start with DAsim_, DAmerge_, DAtrain_ or DAval_) and nothing else:
# jobs of other runs, such as the BDR_NN training (nnsim_..., nntrain_...), are not touched.
#   bash cancel_nn.sh          shows the jobs and asks before cancelling
#   bash cancel_nn.sh yes      cancels without asking
# Finished work is kept: pool files, merged data, finished or paused members (their checkpoints) stay on disk, and bash submit_nn.sh continues from there.
ids=$(squeue --me -h -o "%F %j" 2>/dev/null | awk '$2 ~ /^DA(sim|merge|train|val)_/ {print $1}' | sort -u)
if [ -z "$ids" ]; then echo "no jobs of a DAISIE_A_NN run in the queue"; exit 0; fi
squeue --me -h -o "%i %j %T %M %R" | awk '$2 ~ /^DA(sim|merge|train|val)_/'
if [ "$1" != yes ]; then read -r -p "cancel these jobs? (yes/no) " ans; [ "$ans" = yes ] || { echo "nothing cancelled"; exit 0; }; fi
echo $ids | xargs scancel && sleep 5 && echo "cancelled; still in the queue:" && squeue --me -h -o "%i %j %T" | awk '$2 ~ /^DA(sim|merge|train|val)_/'
