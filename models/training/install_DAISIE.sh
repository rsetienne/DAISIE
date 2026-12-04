#!/bin/bash
# Installs DAISIE (with DAISIE_A_NN) and the R packages it needs into a personal library and tests the result.  Run it ONCE, by hand, on
# an interactive node of Habrok (compiling needs one):
#     srun --time=02:00:00 --cpus-per-task=2 --mem=8GB --pty bash
#     bash install_DAISIE.sh                        # DAISIE from the repository that this folder is in (models/training/ of DAISIE)
#     bash install_DAISIE.sh /path/to/DAISIE_x.y.z.tar.gz   # or from a tarball, or from a folder with DESCRIPTION
# It uses the R_MODULE and DAISIE_LIB of config.sh.
set -e
cd "$(dirname "$0")"; HERE=$PWD; source ./config.sh
mkdir -p "$DAISIE_LIB"; if [ -z "$NO_MODULES" ]; then module purge; module load "$R_MODULE"; fi; export R_LIBS_USER="$DAISIE_LIB"
is_daisie_dir() { [ -f "$1/DESCRIPTION" ] && grep -q '^Package: DAISIE' "$1/DESCRIPTION"; }
SRC=${1:-$DAISIE_SRC}
if [ -z "$SRC" ]; then
  if is_daisie_dir "$HERE/../.."; then SRC=$(cd "$HERE/../.." && pwd)
  else SRC=$(ls -t "$HERE"/DAISIE_*.tar.gz 2>/dev/null | head -n 1); fi
fi
[ -n "$SRC" ] && { [ -f "$SRC" ] || is_daisie_dir "$SRC"; } || { echo "cannot find DAISIE: give a tarball or a folder as the first argument (or set DAISIE_SRC)"; exit 1; }
echo "installing DAISIE from $SRC into $DAISIE_LIB"
Rscript -e 'options(repos = c(CRAN = "https://cloud.r-project.org")); lib <- Sys.getenv("R_LIBS_USER");
            need <- setdiff(c("Rcpp", "RcppEigen", "RcppParallel", "BH", "DDD", "deSolve", "doParallel", "foreach", "magrittr", "Matrix",
                              "pracma", "rootSolve", "subplex", "tensor", "testit", "digest"),
                            rownames(installed.packages(lib.loc = c(lib, .libPaths()))));
            if (length(need)) install.packages(need, lib = lib, Ncpus = 2)'
if [ -d "$SRC" ]; then                      # a folder: build the tarball first (this leaves out the models/ folder, as .Rbuildignore says)
  W=$(mktemp -d); (cd "$W" && R CMD build --no-build-vignettes --no-manual "$SRC"); SRC=$(ls "$W"/DAISIE_*.tar.gz | head -n 1)
fi
R CMD INSTALL --library="$DAISIE_LIB" "$SRC"
Rscript check_DAISIE.R
