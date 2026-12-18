#!/bin/sh
# Pentadiagonal solves of the parallel engine by the block partition method (numerics.tridiag = partition, the
# default on the GPU): the system is cut into 2x2 blocks (block-tridiagonal) and solved on all threads of a team.
# Reference: the serial backend (banded LU of the same matrices). Cases:
#   1. plasma.smooth_length (vector filter of j_r, j_phi; scalar filter of j_z and the m = 0 densities), regression deck
#   2. numerics.beam_smooth_length (the same filter on the beam current), regression deck
#   3. dielectric slice matrices: dielectric-lined metal tube (tests/dielectric_dwa.deck, m = 0, 1, offset bunch)
# Tolerances as in the regression test (order of the atomic sums on the GPU). Each case must also differ from the
# run without the feature, so that a wrong solve cannot pass unnoticed.
# usage: sh tests/band_partition.sh <gempic_rz> <compare_columns> <backend: openmp | cuda>
set -e
abspath() { (cd "$(dirname "$1")" && echo "$(pwd)/$(basename "$1")"); }
EXE=$(abspath "$1")
CMP=$(abspath "$2")
BACKEND=${3:-openmp}
SRC=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
cd "$WORK"
export OMP_PROC_BIND=false
# case <name> <deck> <axis file> <options...>: serial against $BACKEND with the partition method
check() {
  name=$1; deck=$2; axis=$3; shift 3
  echo "--- $name: serial against $BACKEND (partition)"
  "$EXE" "$deck" numerics.backend=serial output.dir=ser "$@" > ser.log
  "$EXE" "$deck" numerics.backend=$BACKEND numerics.tridiag=partition output.dir=par "$@" > par.log
  "$CMP" ser/$axis par/$axis 1e-6 1e-9
  if [ -f ser/bunches.txt ]; then "$CMP" ser/bunches.txt par/bunches.txt 1e-6 1e-9; fi
  if "$CMP" off/$axis par/$axis 1e-6 1e-9 > /dev/null 2>&1; then
    echo "$name has no effect on the fields: the test would not see a wrong solve"
    exit 1
  fi
  rm -rf ser par
}
R="$SRC/tests/regression.deck"
"$EXE" "$R" numerics.backend=serial output.dir=off > off.log
check smooth_length "$R" axis_00005.txt plasma.smooth_length=1k0^-1 plasma.smooth_length_m0=2k0^-1
check beam_smooth_length "$R" axis_00005.txt numerics.beam_smooth_length=2k0^-1
rm -rf off
D="$SRC/tests/dielectric_dwa.deck"
DO="grid.m_max=1 bunch.x0=10um grid.z_end=0.3mm output.every=15"
"$EXE" "$D" numerics.backend=serial output.dir=off $DO dielectric.epsilon=1 > off.log
check dielectric "$D" axis_00015.txt $DO
cd - > /dev/null
rm -rf "$WORK"
echo "band-partition test passed"
