#!/bin/sh
# Plasma electrons that go to the beam list and back (numerics.trap_gamma below the quiver gamma), tests/trap_return.deck.
# Reference: the same run with trap_gamma = 1000, where all electrons stay in the stream.
#   1. trap_gamma = 1000: no electron returns, no warning, less than 0.5 % of the on-axis E_x above 2.5 k0 (rms).
#   2. trap_gamma = 20: more than 100 electrons return; the share above 2.5 k0 is measured and, if it is more than 3
#      times that of 1., the run must have printed its warning (exactly once).
#   3. (with <mpiexec>) 3 ranks: the same warning, with the same numbers, as on one rank.
# usage: sh tests/trap_return.sh <gempic_rz> <backend: serial | openmp | cuda> [<mpiexec>]
set -e
abspath() { (cd "$(dirname "$1")" && echo "$(pwd)/$(basename "$1")"); }
EXE=$(abspath "$1")
BACKEND=${2:-openmp}
MPIEXEC=${3:-}
SRC=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
cd "$WORK"
export OMP_PROC_BIND=false
D="$SRC/tests/trap_return.deck"
W="plasma electrons went to the beam list and back"
returned() { sed -n 's/.*from the beam list to streaming: //p' "$1"; }
# rms share [%] of the axis E_x at |k| > 2.5 k0: 1 - (Fourier components up to 2.5 k0) / total, Hann window
high() {
  awk '!/^#/ { x[n] = $1; e[n++] = $2 }
    END { pi = atan2(0, -1); L = n * (x[1] - x[0]); if (L < 0) L = -L; k0 = 2 * pi / 0.8
      for (i = 0; i < n; i++) { e[i] *= 0.5 - 0.5 * cos(2 * pi * i / (n - 1)); tot += e[i] * e[i] * n }
      for (m = 0; 2 * pi * m / L <= 2.5 * k0; m++) {
        c = s = 0
        for (i = 0; i < n; i++) { c += e[i] * cos(2 * pi * m * i / n); s += e[i] * sin(2 * pi * m * i / n) }
        low += (m ? 2 : 1) * (c * c + s * s)
      }
      h = 1 - low / tot; printf "%.4f\n", 100 * sqrt(h > 0 ? h : 0) }' "$1"
}
"$EXE" "$D" numerics.backend=$BACKEND numerics.trap_gamma=1000 output.dir=ref > ref.log &
P1=$!
"$EXE" "$D" numerics.backend=$BACKEND output.dir=low > low.log &
P2=$!
wait $P1
wait $P2
R=$(high ref/axis_00009.txt); H=$(high low/axis_00009.txt)
echo "  1. trap_gamma = 1000: $(returned ref.log) returned, E_x above 2.5 k0: $R %"
[ "$(returned ref.log)" = 0 ]
! grep -q "$W" ref.log
awk -v r="$R" 'BEGIN { exit !(r < 0.5) }'
echo "  2. trap_gamma = 20:   $(returned low.log) returned, E_x above 2.5 k0: $H %"
[ "$(returned low.log)" -gt 100 ]
if awk -v r="$R" -v h="$H" 'BEGIN { exit !(h > 3 * r) }'; then [ "$(grep -c "$W" low.log)" = 1 ]; fi
grep "$W" low.log | cut -c1-150
if [ -n "$MPIEXEC" ]; then
  OMP_NUM_THREADS=1 "$MPIEXEC" -n 3 "$EXE" "$D" numerics.backend=$BACKEND output.dir=mpi > mpi.log
  grep "$W" low.log > a.txt; grep "$W" mpi.log > b.txt
  cmp a.txt b.txt
  echo "  3. 3 MPI ranks: the same warning"
fi
cd /
rm -rf "$WORK"
echo "trap return test passed ($BACKEND)"
