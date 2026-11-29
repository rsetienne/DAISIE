# Settings shared by all steps of a DAISIE_A_NN training run (one model = one archipelago layout, see layout_def.R).
# Edit here, not in the other scripts.  Every script does:  source ./config.sh   (from the folder that holds the scripts).
#   MODE=trial        tiny sizes, folder trial/   (run this first)
#   MODE=small        100,000 archipelagos, 2 members, folder small/ (about two hours on one computer with run_local.sh small)
#   MODE=production   the real run, folder run/   (default)

export R_MODULE=${R_MODULE:-R/4.5.1-gfbf-2025a}                                       # the R module of Habrok; check with `module spider R`
export PY_MODULE=${PY_MODULE:-PyTorch/2.7.1-foss-2024a-CUDA-12.6.0}                   # the PyTorch module (brings Python and numpy); check with `module spider PyTorch`
# The R library with DAISIE (a version with DAISIE_A_NN); install_DAISIE.sh installs it there.  Or set DAISIE_LIB yourself.
export DAISIE_LIB=${DAISIE_LIB:-$HOME/R/DAISIE_lib_R451}
MODE=${MODE:-production}

case "$MODE" in
  production)
    RUN=run
    N_TASKS=100           # simulation tasks 0..99 give the training archipelagos, task 100 gives the held-out check archipelagos
    N_PER_TASK=50000      # accepted archipelagos per training task:  100 x 50,000 = 5,000,000 (BDR_NN used 10 million networks per model).
                          # Measured for the layout of layout_def.R: 23 ms per draw, half of the draws accepted: about 40 minutes per task
    N_CHECK=20000         # held-out check archipelagos (never used for training)
    EPOCHS=200; PATIENCE=100000   # PATIENCE=100000: the training never stops early; the weights of the pass with the lowest validation loss are kept
    # An epoch (pass) shows every training archipelago once (in batches of 1,024); the learning rate falls in a straight line from 0.001 to 0 over the EPOCHS passes.
    NDRAWS=1000           # posterior draws per check archipelago in the validation
    T_SIM=03:00:00; T_MERGE=01:00:00; T_TRAIN=23:50:00; T_VAL=03:00:00; MEM_SIM=4G; MEM_MERGE=16G; MEM_TRAIN=16G; CPUS_TRAIN=4
    TRAIN_MAX_MIN=1380    # a member pauses itself after this many minutes in one job (the Slurm limit minus 50 minutes) and continues in the next job (bash submit_nn.sh again)
    SEED_BASE=300000000 ;;
  trial)
    RUN=trial
    N_TASKS=2; N_PER_TASK=2000; N_CHECK=500
    EPOCHS=3; PATIENCE=100000; NDRAWS=200
    T_SIM=00:30:00; T_MERGE=00:10:00; T_TRAIN=00:30:00; T_VAL=00:20:00; MEM_SIM=4G; MEM_MERGE=8G; MEM_TRAIN=8G; CPUS_TRAIN=4
    TRAIN_MAX_MIN=20
    SEED_BASE=900000000 ;;
  small)
    # a small model that one computer can make in a few hours (run_local.sh small): to try the method, not for real use
    RUN=small
    N_TASKS=4; N_PER_TASK=25000; N_CHECK=5000
    EPOCHS=100; PATIENCE=100000; NDRAWS=1000
    T_SIM=03:00:00; T_MERGE=00:30:00; T_TRAIN=04:00:00; T_VAL=01:00:00; MEM_SIM=4G; MEM_MERGE=8G; MEM_TRAIN=8G; CPUS_TRAIN=4
    TRAIN_MAX_MIN=230
    SEED_BASE=600000000 ;;
  *) echo "MODE must be trial, small or production"; return 1 2>/dev/null || exit 1 ;;
esac
SEEDS_PER_TASK=5000000   # task t uses the seeds  SEED_BASE + t * 5,000,000 + 1, 2, 3, ...  (the highest seed must stay below 2,147,483,647)
SIM_THROTTLE=${SIM_THROTTLE:-200}   # at most this many simulation tasks run at the same time (0 = no limit); to be kind to other users of the cluster

N_MEMBERS=5; [ "$MODE" = trial ] && N_MEMBERS=1; [ "$MODE" = small ] && N_MEMBERS=2
# the name of the layout (layout_def.R) is part of the names of the results
LAYOUT_NAME=$(sed -n 's/^ *name *= *"\([A-Za-z0-9_-]*\)".*/\1/p' layout_def.R | head -n 1)
export MODE RUN N_TASKS N_PER_TASK N_CHECK EPOCHS PATIENCE NDRAWS N_MEMBERS LAYOUT_NAME

# On Habrok the `module` command exists.  Set NO_MODULES=1 to skip it (for a test on another machine).
load_r()  { if [ -z "$NO_MODULES" ]; then module purge; module load "$R_MODULE"; fi; export R_LIBS_USER="$DAISIE_LIB"; }
load_py() { if [ -z "$NO_MODULES" ]; then module purge; module load "$PY_MODULE"; fi; PYTHON=${PYTHON:-python}; export PYTHON; }
