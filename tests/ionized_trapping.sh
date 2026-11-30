#!/bin/sh
# Ionization electrons from a short source trapped in a beam-driven bubble (tests/ionized_trapping.deck):
#   1. with numerics.trap_gamma_ion = 0 and ionized_source_weight = true the trapped bunch (centroid, rms length,
#      transverse momentum) does not depend on the dopant density (1e15 vs 1e13 cm^-3): its own charge (0.1 fC at
#      1e15) is physically negligible. With the defaults the slice march piles the charge of the nearly trapped
#      electrons up as for a source present at every level; the field of that charge heats the bunch transversely
#      (u_perp at 1e15 several times the value with the fix).
#   2. the same keys on a short deck with a z-localized He+ dopant (tests/analytic_inject.deck): backend = serial
# usage: sh tests/ionized_trapping.sh <gempic_rz> <compare_columns> [backend] [quick]   (quick: part 2 only)
set -e
abspath() { (cd "$(dirname "$1")" && echo "$(pwd)/$(basename "$1")"); }
EXE=$(abspath "$1"); CMP=$(abspath "$2"); BACKEND=${3:-openmp}; QUICK=${4:-}
SRC=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
cd "$WORK"
O="numerics.backend=$BACKEND"
FIX="numerics.trap_gamma_ion=0 numerics.ionized_source_weight=true"
# spot electrons (species -30) near the trapping point: N, <zeta> [um], rms [nm], u_perp rms (charge-weighted)
stats() {
  awk '!/^#/ && $8 == -30 && $3 > 94 && $3 < 112 { n++; w = -$7; q += w; s += w * $3; s2 += w * $3 * $3
         u += w * ($4 * $4 + $5 * $5) }
       END { if (q <= 0) { print 0, 0, 0, 0; exit } m = s / q; v = s2 / q - m * m; if (v < 0) v = 0
             printf "%d %.5f %.3f %.5f\n", n, m, sqrt(v) * 1e3, sqrt(u / q) }' "$(ls "$1"/beam_*.txt | tail -1)"
}
if [ -z "$QUICK" ]; then
  # 1
  "$EXE" "$SRC/tests/ionized_trapping.deck" $O $FIX output.dir=f15 > f15.log
  "$EXE" "$SRC/tests/ionized_trapping.deck" $O $FIX "ion He.density=1e13 cm^-3" output.dir=f13 > f13.log
  "$EXE" "$SRC/tests/ionized_trapping.deck" $O output.dir=l15 > l15.log
  A=$(stats f15); B=$(stats f13); L=$(stats l15)
  echo "$A $B $L" | awk '{
    printf "  fix, n_dop 1e15: N %d  <zeta> %.4f um  rms %.1f nm  u_perp %.4f\n", $1, $2, $3, $4
    printf "  fix, n_dop 1e13: N %d  <zeta> %.4f um  rms %.1f nm  u_perp %.4f\n", $5, $6, $7, $8
    printf "  defaults, 1e15:  N %d  <zeta> %.4f um  rms %.1f nm  u_perp %.4f\n", $9, $10, $11, $12
    ok = $1 > 1000 && $5 > 1000 && ($2 - $6 < 0.01 && $6 - $2 < 0.01) && ($3 < 1.03 * $7 && $7 < 1.03 * $3) &&
         ($4 < 1.05 * $8 && $8 < 1.05 * $4) && $4 < 0.03 && $12 > 3 * $4
    exit !ok }'
fi
# 2 (cuda: atomic deposition in a nondeterministic order, equal to rounding)
if [ "$BACKEND" = cuda ]; then T="1e-6 1e-9"; else T="1e-9 1e-12"; fi
if [ "$BACKEND" != serial ]; then
  sed 's/^ion .*/ion He { element = He;  charge_state = 1;  ionization = adk;  profile = own;  density = 1e15 cm^-3;  r_max = 3 um;  mobile = false;  z_points = 4, 4.001, 5.999, 6 um;  z_values = 0, 1, 1, 0 }/' \
    "$SRC/tests/analytic_inject.deck" > short.deck
  grep -q "^ion He" short.deck
  "$EXE" short.deck $FIX numerics.backend=serial output.dir=s0 > s0.log
  "$EXE" short.deck $FIX $O output.dir=s1 > s1.log
  for f in ionization.txt bunches.txt axis_00020.txt; do "$CMP" s0/$f s1/$f $T; done
  echo "  backend $BACKEND = serial (short dopant layer, trap_gamma_ion = 0, ionized_source_weight)"
fi
cd - > /dev/null
rm -rf "$WORK"
echo "ionized trapping test passed ($BACKEND)"
