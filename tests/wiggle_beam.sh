#!/bin/sh
# Intense beam with large betatron angles in a plasma lens (tests/wiggle_beam.deck: gamma 2200, 0.64 nC flat-top
# of 8 um = 24 kA, matched flat Gaussian sigma_x 1.6 um / sigma_y 0.1 um, K_rms ~ 100, dz = 5 um, 1.2 mm).
# Reference: a matched beam in a linear lens keeps its emittance and size (single-particle optics). The beam's
# self-field turns with the betatron motion; pushed in the fields of s^0 only (beam_field = level) the beam heats
# up (eps_ny +11.4 %, sigma_y +5.8 % at 1.2 mm on atto, 2026-12-08), with beam_field = mean +1.3 % / +0.9 %.
# Checks: (1) with a plasma lens and no undulator, beam_field = auto selects mean (summary line);
#         (2) auto: eps_ny and sigma_y grow by less than 4 % and 3 %;
#         (3) level: eps_ny grows by more than 7 % (the test still tells the two pushes apart).
# usage: sh tests/wiggle_beam.sh <gempic_rz> [backend]
set -e
abspath() { (cd "$(dirname "$1")" && echo "$(pwd)/$(basename "$1")"); }
EXE=$(abspath "$1"); BACKEND=${2:-openmp}
SRC=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
cd "$WORK"
O="numerics.backend=$BACKEND"
growth() {  # <dir> <column>: last / first - 1 of bunch b, in %
  awk -v c="$2" '$3 == "b" { if (!n++) a = $c; b = $c } END { printf "%.2f", 100 * (b / a - 1) }' "$1/bunches.txt"
}
check() {  # <label> <value> <op> <limit>
  if awk -v v="$2" -v o="$3" -v l="$4" 'BEGIN { exit !(o == "<" ? v < l : v > l) }'; then
    echo "  $1 = $2 % ($3 $4 %)  ok"
  else
    echo "  $1 = $2 %, expected $3 $4 %  FAILED"; exit 1
  fi
}
"$EXE" "$SRC/tests/wiggle_beam.deck" $O output.dir=auto > auto.log
if grep -q "beam field mean of s^0, s^1" auto.log; then
  echo "  beam_field = auto with a plasma lens: mean  ok"
else
  echo "  beam_field = auto with a plasma lens did not select mean  FAILED"; exit 1
fi
check "auto:  eps_ny growth" "$(growth auto 11)" "<" 4
check "auto:  sigma_y growth" "$(growth auto 9)" "<" 3
"$EXE" "$SRC/tests/wiggle_beam.deck" $O numerics.beam_field=level output.dir=level > level.log
check "level: eps_ny growth" "$(growth level 11)" ">" 7
echo "wiggle_beam: all checks passed"
cd / && rm -rf "$WORK"
