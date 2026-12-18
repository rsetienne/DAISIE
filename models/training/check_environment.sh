#!/bin/bash
# Checks that the modules and packages are there.  Run it on an interactive node after install_DAISIE.sh:  bash check_environment.sh
# It changes nothing; a step is stopped after CHECK_TIMEOUT seconds (default 300).  The trial (bash submit_nn.sh trial) tests the same in real jobs.
cd "$(dirname "$0")"; source ./config.sh
T=${CHECK_TIMEOUT:-300}
say()  { echo; echo "[$(date +%H:%M:%S)] $*"; }
run()  { local t0=$SECONDS; timeout "$T" "$@"; local rc=$?
         if [ $rc -eq 124 ]; then echo "TIMEOUT  stopped after $T s"; elif [ $rc -ne 0 ]; then echo "FAILED   (exit code $rc)"; else echo "(took $((SECONDS - t0)) s)"; fi; return 0; }
say "1. R: loading the module $R_MODULE (the R library is $DAISIE_LIB)"
if [ -z "$NO_MODULES" ]; then module purge; module load "$R_MODULE" && echo "OK  module $R_MODULE" || echo "WRONG  the module $R_MODULE cannot be loaded: edit R_MODULE in config.sh"; fi
export R_LIBS_USER="$DAISIE_LIB"
say "2. R: does the installed DAISIE fit these scripts? (check_DAISIE.R)"
run Rscript check_DAISIE.R
say "3. Python: loading the module $PY_MODULE"
if [ -z "$NO_MODULES" ]; then module purge; module load "$PY_MODULE" && echo "OK  module $PY_MODULE" || echo "WRONG  the module $PY_MODULE cannot be loaded: edit PY_MODULE in config.sh"; fi
say "4. Python: importing numpy and torch (the first import on a node can take minutes)"
run ${PYTHON:-python} -c "import sys, numpy, torch; print('OK  python', sys.version.split()[0], ' numpy', numpy.__version__, ' torch', torch.__version__)"
say "5. The machine and the folder"
echo "$(nproc) cores visible here"; echo "this folder should be on /scratch:  $(pwd)"
echo; echo "[$(date +%H:%M:%S)] done"
