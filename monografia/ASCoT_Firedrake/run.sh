#!/usr/bin/env bash
# Activate the firedrake environment before invoking this script.
set -euo pipefail
ascot_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
export PYTHONPATH="$ascot_root${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-1}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-1}"
# Let petsc4py/slepc4py use their compiled configuration, not variables
# inherited from a different PETSc installation. This affects only the child.
if [ "$#" -eq 0 ]; then
    set -- "$ascot_root/test/test.py"
fi
exec env -u PETSC_DIR -u PETSC_ARCH -u SLEPC_DIR python "$@"
