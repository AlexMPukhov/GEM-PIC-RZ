#!/bin/sh
# numerics.theta_stiff in the parallel engine with the partition method (numerics.tridiag = partition, the default
# on the GPU): the solves with S = 1 - a Lap and with the pentadiagonal matrix 16 - al1 Lap + al2 Lap^2, factored
# as al2 (Lap - lambda_+) (Lap - lambda_-), run on all threads of a team. Reference: the serial backend
# (FieldSolver: Thomas for S, banded LU of the assembled pentadiagonal matrix). tests/regression.deck with
#   theta_stiff = 1    real shifts lambda_+-  (al1^2 > 64 al2)
#   theta_stiff = 0.3  complex shifts         (al1^2 < 64 al2)
# Same tolerances as the regression test (order of the atomic sums on the GPU). Sanity check: the stiff run must
# differ from the plain one (tests/reference) by more than these tolerances.
# usage: sh tests/stiff_partition.sh <gempic_rz> <compare_columns> <backend: openmp | cuda>
set -e
abspath() { (cd "$(dirname "$1")" && echo "$(pwd)/$(basename "$1")"); }
EXE=$(abspath "$1")
CMP=$(abspath "$2")
BACKEND=${3:-openmp}
SRC=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
cd "$WORK"
export OMP_PROC_BIND=false
DECK="$SRC/tests/regression.deck"
for c in 1 0.3; do
  echo "--- theta_stiff = $c: serial against $BACKEND (partition)"
  "$EXE" "$DECK" numerics.backend=serial numerics.theta_stiff=$c output.dir=ser > ser.log
  "$EXE" "$DECK" numerics.backend=$BACKEND numerics.tridiag=partition numerics.theta_stiff=$c output.dir=par > par.log
  "$CMP" ser/axis_00005.txt par/axis_00005.txt 1e-6 1e-9
  "$CMP" ser/bunches.txt par/bunches.txt 1e-6 1e-9
  if "$CMP" "$SRC/tests/reference/axis_00005.txt" par/axis_00005.txt 1e-6 1e-9 > /dev/null 2>&1; then
    echo "theta_stiff = $c has no effect on the fields: the test would not see a wrong solve"
    exit 1
  fi
  rm -rf ser par
done
cd - > /dev/null
rm -rf "$WORK"
echo "stiff-partition test passed"
