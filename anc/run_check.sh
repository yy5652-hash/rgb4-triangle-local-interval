#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
PYTHON=${PYTHON:-python3}
unset PYTHONOPTIMIZE
if ! "$PYTHON" -B -c 'import sys; sys.exit(0 if __debug__ else 1)'; then
    printf '%s\n' 'Certificate replay requires a working Python with assertions enabled.' >&2
    exit 1
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
replay_tmp=$(mktemp -d "$PWD/.replay.XXXXXX")
trap 'rm -rf -- "$replay_tmp"' EXIT
export TMPDIR="$replay_tmp"
case "$1" in
    check_endpoints) "$PYTHON" -B rounds/check_endpoints.py ;;
    check_*) "$PYTHON" -B "v1/$1.py" ;;
    round22_stream)
        "$PYTHON" -B rounds/round22_certificate.py --stream |
        "$PYTHON" -B rounds/round22_replay.py
        ;;
    round29_referee) (cd rounds && "$PYTHON" -B round29_referee.py) ;;
    *) "$PYTHON" -B "rounds/$1.py" "${@:2}" ;;
esac
