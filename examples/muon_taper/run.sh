#!/bin/sh
# The runs of examples/muon_taper/README.md: decks, runs (4 at a time), numbers and figures.
#   sh run.sh <gempic_rz> [threads per run]
# About 1 minute for each 30 cm run and 4 minutes for each 1 m run on 8 cores.
set -e
EXE=$(cd "$(dirname "$1")" && pwd)/$(basename "$1")
T=${2:-8}
HERE=$(cd "$(dirname "$0")" && pwd)
G="$HERE/make_deck.sh"
export OMP_NUM_THREADS=$T OMP_PROC_BIND=false
# a) 30 cm, 5th bucket, design 0.5 GV/m: taper against uniform density; the same taper for a rigid driver (100 GeV)
LEN=0.3 XI0=4850 sh "$G" taper > taper.deck
LEN=0.3 XI0=4850 sh "$G" uniform > uniform.deck
LEN=0.3 XI0=4850 ED=100 NAME=taper_rigid sh "$G" taper > taper_rigid.deck
# b) pi- with decay in its own taper (the pion is slower: more slip, steeper profile)
LEN=0.3 XI0=4850 SPECIES=pion- DECAY=on QW=1000 NAME=taper_pion sh "$G" taper > taper_pion.deck
# c) 1 m: the same design, and a gentler one in the 8th bucket
LEN=1 XI0=4850 NAME=long_5 sh "$G" taper > long_5.deck
LEN=1 XI0=8000 GRAD=0.35 NAME=long_8 sh "$G" taper > long_8.deck
# d) convergence of a): half the step along z with 4 passes per slice; half the cells in zeta and r
LEN=0.3 XI0=4850 DZ=1 NAME=taper_dz sh "$G" taper | sed 's/^numerics { /numerics { iterations = 4; /' > taper_dz.deck
LEN=0.3 XI0=4850 NAME=taper_fine sh "$G" taper |
  sed -e 's/dr = [0-9.]* um/dr = 8.4025 um/' -e 's/dzeta = [0-9.]* um/dzeta = 4.2012 um/' > taper_fine.deck
for set in "taper uniform taper_rigid taper_pion" "long_5 long_8 taper_dz taper_fine"; do
  for d in $set; do "$EXE" $d.deck numerics.backend=openmp > $d.log 2>&1 & done
  wait
done
python3 "$HERE/plot.py" taper.deck uniform.deck taper_rigid.deck taper_pion.deck -o muon_taper.png | tee numbers.txt
python3 "$HERE/plot.py" long_5.deck long_8.deck -o muon_taper_1m.png | tee -a numbers.txt
python3 "$HERE/plot.py" taper.deck taper_dz.deck taper_fine.deck -o muon_taper_convergence.png | tee -a numbers.txt
awk '$3 == "witness" && ($1 == 0 || $1 == 150) { print "pion charge [pC] at z =", $2, "mm:", $5 }' taper_pion/bunches.txt | tee -a numbers.txt
