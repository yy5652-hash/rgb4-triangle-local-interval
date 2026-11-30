#!/bin/sh
# Runs all checks and stops at the first failure.  Usage: sh run_all.sh [python]
set -eu
cd "$(dirname "$0")"
PY="${1:-python3}"
export OMP_NUM_THREADS=1
unset PYTHONOPTIMIZE PYTHONPATH || true
"$PY" -I -B - <<'PYEOF'
import hashlib, sys
if not __debug__:
    sys.exit("refusing to run with optimisation switched on")
need = {'README.md', 'run_all.sh', 'check_witness_field.py', 'check_interval_symbolic.py',
        'check_numeric_crosscheck.py', 'out/check_witness_field.txt',
        'out/check_interval_symbolic.txt', 'out/check_numeric_crosscheck.txt'}
seen = set()
for line in open('SHA256SUMS'):
    digest, name = line.split()
    if hashlib.sha256(open(name, 'rb').read()).hexdigest() != digest:
        sys.exit("checksum mismatch: " + name)
    seen.add(name)
if not need <= seen:
    sys.exit("SHA256SUMS is incomplete")
print("checksums of %d files agree" % len(seen))
PYEOF
mkdir -p run_out
for name in check_witness_field check_interval_symbolic check_numeric_crosscheck
do
  echo "running $name.py"
  if ! "$PY" -I -B "$name.py" > "run_out/$name.txt" 2>&1
  then
    tail -n 5 "run_out/$name.txt"
    echo "FAILED: $name.py"
    exit 1
  fi
  if ! cmp -s "run_out/$name.txt" "out/$name.txt"
  then
    echo "FAILED: the output of $name.py differs from out/$name.txt"
    exit 1
  fi
  tail -n 1 "run_out/$name.txt"
done
echo "ALL CHECKS PASSED; every output agrees with the recorded one"
