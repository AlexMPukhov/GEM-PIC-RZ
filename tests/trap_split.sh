#!/bin/sh
# Splitting of heavy trapped macroparticles (numerics.trap_max_charge, trap_split_max), tests/trap_split.deck:
# a driver bunch in a plasma on a stretched radial grid; with trap_gamma = 0 sheath electrons are trapped from step 4.
#   1. huge limit (1e9 pC) = off: the outputs are identical (nothing is split).
#   2. exact split, against the unsplit run as the reference: the pieces of a particle keep its momentum and zeta
#      exactly, so they are grouped by (u_x, u_y, u_z, zeta). At the first step with trapping (the runs are identical
#      before it) every trapped particle of the unsplit run has a group with n = min(ceil(|q|/limit), trap_split_max)
#      pieces, equal charges, the same total charge, the same centre of charge (x, y, r) and so the same momentum and
#      current. At a later step (about 250 trapped) the same group rules hold for every group of the split run: n
#      from the total charge of the group, equal charges, all pieces on one ray and within one radial cell (0.5 um).
#   3. serial = <backend> with the split (to rounding; cuda: atomic order).
#   4. (with <mpiexec>) MPI pipeline: 1 rank pipelined = serial (identical), 3 ranks = serial; with <gpu-emulation exe>
#      also the march of the blocks on the device (Engine::marchBlock), 3 ranks = serial.
#   5. numerics.trap_max_charge = auto (default): the run summary gives the limit 2 pi (c/omega_p) dr_min dz n0 /
#      (ppc_r ppc_phi) (computed here independently); all trapped electrons of this deck are lighter: identical to off.
# usage: sh tests/trap_split.sh <gempic_rz> <compare_columns> <backend: serial | openmp | cuda> [<mpiexec> [<gpuemu exe>]]
set -e
abspath() { (cd "$(dirname "$1")" && echo "$(pwd)/$(basename "$1")"); }
EXE=$(abspath "$1")
CMP=$(abspath "$2")
BACKEND=${3:-openmp}
MPIEXEC=${4:-}
EMU=${5:+$(abspath "$5")}
SRC=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
cd "$WORK"
export OMP_PROC_BIND=false
D="$SRC/tests/trap_split.deck"
L=1e-4      # limit [pC]
CAP=6       # trap_split_max (the heaviest trapped particles, ~2e-3 pC, would need ~20 pieces)
SPLIT="numerics.trap_max_charge=${L}pC numerics.trap_split_max=$CAP"
"$EXE" "$D" numerics.backend=serial numerics.trap_max_charge=off output.dir=off > off.log
# 1
"$EXE" "$D" numerics.backend=serial numerics.trap_max_charge=1e9pC output.dir=huge > huge.log
for f in bunches.txt axis_00010.txt beam_00010.txt; do cmp off/$f huge/$f; done
grep -q "heavier than 1e+09 pC" huge.log
echo "  1. trap_max_charge = 1e9 pC: identical to off"
# 2
"$EXE" "$D" numerics.backend=serial $SPLIT output.dir=spl > spl.log
first=$(for f in off/beam_*.txt; do
  if awk '!/^#/ && $8 == -1 { n++ } END { exit !(n > 0) }' $f; then basename $f; break; fi; done)
[ -n "$first" ]
# groups of species -1 by (ux, uy, uz, zeta): n, sum q, sum q x, sum q y, sum q r, min/max q, max |cross| (ray), r range
groups='!/^#/ && $8 == -1 { k = $4 " " $5 " " $6 " " $3; n[k]++; q[k] += $7; qx[k] += $7 * $1; qy[k] += $7 * $2
  r = sqrt($1 * $1 + $2 * $2); qr[k] += $7 * r
  if (!(k in qmin) || $7 < qmin[k]) qmin[k] = $7; if (!(k in qmax) || $7 > qmax[k]) qmax[k] = $7
  if (!(k in rmin) || r < rmin[k]) rmin[k] = r; if (!(k in rmax) || r > rmax[k]) rmax[k] = r
  if (!(k in x0)) { x0[k] = $1; y0[k] = $2 } c = x0[k] * $2 - y0[k] * $1; if (c < 0) c = -c; if (c > cr[k]) cr[k] = c }'
pieces='function ceil(a) { return (a == int(a)) ? a : int(a) + 1 }
  function want(qq) { m = ceil(-qq / L); if (m < 1) m = 1; return m > CAP ? CAP : m }'
awk -v L=$L -v CAP=$CAP -v FN=$first "$pieces"'
  FILENAME == ARGV[1] { if (!/^#/ && $8 == -1) a[$4 " " $5 " " $6 " " $3] = $7 " " $1 " " $2 " " sqrt($1 * $1 + $2 * $2); next }'"$groups"'
  END {
    bad = 0; na = 0; nsplit = 0
    for (k in a) {
      na++; split(a[k], v, " ")
      if (!(k in n)) { print "  no pieces for", k; bad++; continue }
      if (n[k] != want(v[1])) { print "  pieces", n[k], "expected", want(v[1]); bad++ }
      if (n[k] > 1) nsplit++
      d = (q[k] - v[1]) / v[1]; if (d < 0) d = -d; if (d > 2e-6) { print "  charge", q[k], v[1]; bad++ }
      if (qmax[k] - qmin[k] > 2e-6 * -qmin[k]) { print "  unequal pieces", qmin[k], qmax[k]; bad++ }
      for (j = 2; j <= 4; j++) {
        c = (j == 2) ? qx[k] / q[k] : (j == 3) ? qy[k] / q[k] : qr[k] / q[k]
        d = c - v[j]; if (d < 0) d = -d; if (d > 2e-5 * (v[4] + 1e-3)) { print "  centre", j, c, v[j]; bad++ }
      }
    }
    printf "  2a. first trapping (%s): %d particles, %d split, all groups exact: %s\n", FN, na, nsplit, bad ? "NO" : "yes"
    exit !(bad == 0 && na > 0 && nsplit > 0) }' off/$first spl/$first
awk -v L=$L -v CAP=$CAP "$pieces $groups"'
  END {
    bad = 0; ng = 0; np = 0; nsplit = 0; ncap = 0
    for (k in n) {
      ng++; np += n[k]; if (n[k] > 1) nsplit++
      w = want(q[k]); if (w == CAP) ncap++
      if (n[k] != w && n[k] != want(q[k] * (1 + 1e-6)) && n[k] != want(q[k] * (1 - 1e-6))) { print "  pieces", n[k], w; bad++ }
      if (qmax[k] - qmin[k] > 2e-6 * -qmin[k]) { print "  unequal pieces", qmin[k], qmax[k]; bad++ }
      if (cr[k] > 1e-5 * rmax[k] * rmax[k] + 1e-9) { print "  not on one ray", cr[k]; bad++ }
      if (rmax[k] - rmin[k] > 0.5 + 1e-6) { print "  spread", rmax[k] - rmin[k]; bad++ }
    }
    printf "  2b. step 8: %d groups (%d pieces), %d split, %d at trap_split_max: %s\n", ng, np, nsplit, ncap, bad ? "NO" : "yes"
    exit !(bad == 0 && nsplit > 10 && ncap > 0) }' spl/beam_00008.txt
# the split changes the run (otherwise 3 would not test it)
if "$CMP" off/axis_00010.txt spl/axis_00010.txt 1e-9 1e-12 > /dev/null 2>&1; then
  echo "the split has no effect on the fields"; exit 1
fi
# 3
if [ "$BACKEND" != serial ]; then
  if [ "$BACKEND" = cuda ]; then T="1e-6 1e-9"; else T="1e-9 1e-12"; fi
  "$EXE" "$D" numerics.backend=$BACKEND $SPLIT output.dir=par > par.log
  for f in bunches.txt axis_00010.txt; do "$CMP" spl/$f par/$f $T; done
  awk '!/^#/ && $8 == -1 { n++ } END { print n + 0 }' spl/beam_00010.txt > ns.txt
  awk '!/^#/ && $8 == -1 { n++ } END { print n + 0 }' par/beam_00010.txt > np.txt
  cmp ns.txt np.txt
  echo "  3. serial = $BACKEND with the split ($(cat np.txt) trapped pieces at step 10)"
fi
# 4
if [ -n "$MPIEXEC" ]; then
  FLAGS=""
  if $MPIEXEC --version 2>&1 | grep -qiE "open mpi|openrte|open-mpi"; then FLAGS="--oversubscribe"; fi
  GEMPIC_PIPELINE=1 "$EXE" "$D" numerics.backend=serial $SPLIT output.dir=p1 > p1.log
  for f in bunches.txt axis_00010.txt; do "$CMP" spl/$f p1/$f 0 0; done
  $MPIEXEC $FLAGS -n 3 "$EXE" "$D" numerics.backend=serial $SPLIT output.dir=mp3 > mp3.log
  for f in bunches.txt axis_00010.txt; do "$CMP" spl/$f mp3/$f 1e-6 1e-9; done
  echo "  4. MPI pipeline: 1 rank pipelined = serial (identical), 3 ranks = serial"
  if [ -n "$EMU" ]; then
    $MPIEXEC $FLAGS -n 3 "$EMU" "$D" numerics.backend=openmp $SPLIT output.dir=md3 > md3.log
    for f in bunches.txt axis_00010.txt; do "$CMP" spl/$f md3/$f 1e-6 1e-9; done
    echo "     march of the blocks on the device (GPU emulation), 3 ranks = serial"
  fi
fi
# 5: auto (the default): limit 2 pi (c/omega_p) dr_min dz n0 / (ppc_r ppc_phi) of tests/trap_split.deck
"$EXE" "$D" numerics.backend=serial output.dir=auto > auto.log
got=$(sed -n 's/.*trapped macroparticles heavier than \([0-9.e+-]*\) pC (a plasma macroparticle.*/\1/p' auto.log)
awk -v got="$got" 'BEGIN {
  e = 1.602176634e-19; n = 1e24; rp = 2.99792458e8 * sqrt(8.8541878128e-12 * 9.1093837015e-31 / (n * e * e)) * 1e6
  q = 2 * 3.14159265358979 * rp * 0.05 * 4 * 1e6 / (2 * 8) * e * 1e12   # [pC]: rp, dr_min, dz [um], n0 [um^-3]
  d = (got - q) / q; if (d < 0) d = -d
  printf "  5. auto: limit %s pC, expected %.4g pC (c/omega_p = %.4f um)\n", got, q, rp
  exit !(got != "" && d < 1e-3) }'
# the trapped electrons of this deck are all lighter (they come from r < 3 um, dr = dr_min): nothing is split
awk -v L="$got" '!/^#/ && $8 == -1 && -$7 > m { m = -$7 } END { printf "     heaviest trapped %.3g pC < limit: identical to off\n", m; exit !(m > 0 && m < L) }' off/beam_00010.txt
for f in bunches.txt axis_00010.txt beam_00010.txt; do cmp off/$f auto/$f; done

cd - > /dev/null
rm -rf "$WORK"
echo "trap split test passed ($BACKEND)"
