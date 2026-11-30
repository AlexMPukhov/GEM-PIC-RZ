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
#   5. a pulse across a beam-driven wake (tests/analytic_inject.deck): a He+ dopant is ionized only in the steps whose
#      level z = s lies in the focal spot (none from the driver, the wake or a weak pulse along -z crossing the driver)
#   6. backend openmp (or the given backend): the same files as serial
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
"$EXE" "$SRC/tests/analytic_inject.deck" $O output.dir=inj > inj.log
# step k starts at the level z = (k - 1) um; the focus is at z = 5 um, w0 = 2 um
awk '!/^#/ && $1 > 0 { z = ($1 - 1) * 1.0; if (z < 2 || z > 8) { if ($5 != 0) bad = 1; out += $5 } else spot += $5 }
  END { printf "  He+ dopant: freed charge %.3e pC in the steps with the level within 3 um of the focus, %.3e pC elsewhere\n", spot, out
        exit !(spot > 0 && !bad) }' inj/ionization.txt
# 6 (cuda: atomic deposition in a nondeterministic order, equal to rounding)
if [ "$BACKEND" = cuda ]; then T="1e-6 1e-9"; else T="1e-9 1e-12"; fi
if [ "$BACKEND" != serial ]; then
  "$EXE" "$SRC/tests/analytic_inject.deck" numerics.backend=serial output.dir=inj0 > inj0.log
  for f in ionization.txt bunches.txt axis_00020.txt; do "$CMP" inj0/$f inj/$f $T; done
  "$EXE" "$SRC/tests/analytic_side.deck" numerics.backend=serial output.dir=s0 > s0.log
  "$CMP" s0/ionization.txt s1/ionization.txt $T
  "$EXE" hz.deck numerics.backend=serial output.dir=h0 > h0.log
  "$CMP" h0/ionization.txt ha/ionization.txt $T
  echo "  backend $BACKEND = serial (ionization tables, beam-driven wake)"
fi
cd - > /dev/null
rm -rf "$WORK"
echo "analytic laser test passed ($BACKEND)"
