#!/bin/sh
# Analytic laser pulses (block analytic_laser), acting on the particles only:
#   1. test_analytic: the field against the paraxial grid-laser formula and the vacuum Maxwell equations, the drift
#      -a(t_b) of an electron born at rest, the beam push through a side pulse against RK4
#   2. a grid laser propagated by the field solver in vacuum through its focus (tests/analytic_vacuum.deck) against
#      the analytic pulse with the same parameters: E_x maps before, at and behind the focus
#   3. field ionization of dilute H by the pulse of tests/ionization_H.deck given as an analytic pulse along z, with
#      the grid's 25 points per wavelength and with dzeta = 2 k0^-1 (3 points per period: only the sub-steps resolve
#      the carrier): the ionized fraction against the ADK reference (check_physics ionH) and the grid laser
#   4. a side pulse (along x, E along z; tests/analytic_side.deck) at dzeta = 0.25 and 2.5 k0^-1 against the ADK
#      integral over the disk (check_physics ionHside)
#   5. backend openmp (or the given backend): the same files as serial
# usage: sh tests/analytic_laser.sh <gempic_rz> <check_physics> <test_analytic> <compare_columns> [backend]
set -e
abspath() { (cd "$(dirname "$1")" && echo "$(pwd)/$(basename "$1")"); }
EXE=$(abspath "$1"); CHK=$(abspath "$2"); TA=$(abspath "$3"); CMP=$(abspath "$4"); BACKEND=${5:-serial}
SRC=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
cd "$WORK"
O="numerics.backend=$BACKEND"
# 1
"$TA"
# 2
"$EXE" "$SRC/tests/analytic_vacuum.deck" $O output.dir=vac > vac.log
for s in 00000 00025 00050; do "$TA" map vac/map_$s.txt 100 300 12 80 0.01; done
# 3
sed 's/^laser .*/analytic_laser { a0 = 0.01;  waist = 30 k0^-1;  length_1e = 25 k0^-1;  zeta_peak = 90 k0^-1 }/' \
  "$SRC/tests/ionization_H.deck" > hz.deck
grep -q analytic_laser hz.deck
"$EXE" "$SRC/tests/ionization_H.deck" $O output.dir=hg > hg.log
"$EXE" hz.deck $O output.dir=ha > ha.log
"$EXE" hz.deck $O grid.dzeta=2k0^-1 grid.nzeta=90 output.dir=hc > hc.log
"$CHK" ionH hg/ionization.txt
"$CHK" ionH ha/ionization.txt
"$CHK" ionH hc/ionization.txt
f() { awk '!/^#/ { v = $7 } END { print v }' "$1"; }
awk -v g="$(f hg/ionization.txt)" -v a="$(f ha/ionization.txt)" -v c="$(f hc/ionization.txt)" 'BEGIN {
  printf "  H ionized fraction: grid laser %.5f, analytic pulse %.5f (dzeta 0.25), %.5f (dzeta 2)\n", g, a, c
  exit !(a > 0.98 * g && a < 1.02 * g && c > 0.97 * g && c < 1.03 * g) }'
# 4
"$EXE" "$SRC/tests/analytic_side.deck" $O output.dir=s1 > s1.log
"$EXE" "$SRC/tests/analytic_side.deck" $O grid.dzeta=2.5k0^-1 grid.nzeta=100 output.dir=s2 > s2.log
"$CHK" ionHside s1/ionization.txt 0.011 0.03
"$CHK" ionHside s2/ionization.txt 0.011 0.03
# 5
if [ "$BACKEND" != serial ]; then
  "$EXE" "$SRC/tests/analytic_side.deck" numerics.backend=serial output.dir=s0 > s0.log
  "$CMP" s0/ionization.txt s1/ionization.txt 1e-9 1e-12
  "$EXE" hz.deck numerics.backend=serial output.dir=h0 > h0.log
  "$CMP" h0/ionization.txt ha/ionization.txt 1e-9 1e-12
  echo "  backend $BACKEND = serial (ionization tables)"
fi
cd - > /dev/null
rm -rf "$WORK"
echo "analytic laser test passed ($BACKEND)"
