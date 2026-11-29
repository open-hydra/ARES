#!/usr/bin/env bash
# Rebuilds thermo.dat, transport.dat and phase.txt from input.ini and custom.py with ATLAS GPB (thermo = custom).
# ATLAS: source <ATLAS>/scripts/setvars.sh. GPB runs in the conda environment of ATLAS (ct-env); on a machine without
# conda, point ATLAS_PYTHON at the interpreter of that environment, e.g.
#   ATLAS_PYTHON=$HOME/.conda/envs/ct-env/bin/python ./make_tables.sh
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
type ATLAS > /dev/null 2>&1 || { echo "make_tables.sh: no ATLAS (source <ATLAS>/scripts/setvars.sh)"; exit 1; }
rm -rf fromATLAStoSolver
ATLAS GPB
for f in phase.txt thermo.dat transport.dat; do mv "fromATLAStoSolver/air-$f" "$f"; done
rm -rf fromATLAStoSolver __pycache__
