#!/bin/sh
# Pion decay with products, pi -> mu nu (bunch.decay_products, on by default for pions): tests/pion_decay.deck,
# monoenergetic pion test bunches in vacuum over 5 cm. Every pion macroparticle turns into one muon macroparticle of
# the same weight at its own decay time (drawn at loading), so the number of macroparticles stays the same.
# tests/pion_decay.py checks, per bunch: n_pi + n_mu = N at every step; n_pi(z) = N exp(-z / (beta gamma c tau))
# within 4 sigma; every muon has the energy E* = (m_pi^2 + m_mu^2) / (2 m_pi) and the momentum p* = 29.792 MeV/c in
# the pion frame; the lab spectrum is flat between gamma (E* -+ beta p*) (edges, mean, width, Kolmogorov-Smirnov);
# the decay is isotropic; the largest lab angle is asin(p* / (m_mu beta gamma)).
# Then: the run again on the serial host code = the tested backend (the decay times and angles do not depend on the
# backend); decay_products = off gives the weight loss; deck errors.
# usage: sh tests/pion_decay.sh <gempic_rz> <compare_columns> [backend]     (exit 77: skipped, needs numpy and h5py)
set -e
abspath() { (cd "$(dirname "$1")" && echo "$(pwd)/$(basename "$1")"); }
EXE=$(abspath "$1"); CMP=$(abspath "$2"); BACKEND=${3:-openmp}
SRC=$(cd "$(dirname "$0")/.." && pwd)
python3 -c "import numpy, h5py" 2>/dev/null || { echo "pion decay test skipped: needs python3 with numpy and h5py"; exit 77; }
WORK=$(mktemp -d)
cd "$WORK"
D="$SRC/tests/pion_decay.deck"
"$EXE" "$D" numerics.backend=$BACKEND > run.log
grep -q "'fast_mu': mu- from the decay of 'fast'" run.log
grep -q "'real_mu': mu+ from the decay of 'real'" run.log
grep -q "each macroparticle turns into a particle of bunch 'fast_mu'" run.log
python3 "$SRC/tests/pion_decay.py" pion
if [ "$BACKEND" != serial ]; then
  "$EXE" "$D" numerics.backend=serial output.dir=ser > ser.log
  "$CMP" ser/bunches.txt pion/bunches.txt 1e-9 1e-12
  echo "  $BACKEND = serial (bunches.txt of pions and muons, 1e-9)"
fi
# mu -> e nu nu and the chain pi -> mu -> e
M="$SRC/tests/muon_products.deck"
"$EXE" "$M" numerics.backend=$BACKEND > michel.log
grep -q "'mu_e': electrons from the decay of 'mu' (mu -> e nu nu" michel.log
grep -q "'chain_mu_e': electrons from the decay of 'chain_mu'" michel.log
python3 "$SRC/tests/muon_products.py" michel michel.log
if [ "$BACKEND" != serial ]; then
  "$EXE" "$M" numerics.backend=serial output.dir=mser output.particles=false > mser.log
  "$CMP" mser/bunches.txt michel/bunches.txt 1e-9 1e-12
  echo "  $BACKEND = serial (bunches.txt of muons, pions and electrons, 1e-9)"
fi
# without products: the weight loss, no muons
"$EXE" "$D" numerics.backend=$BACKEND "bunch fast.decay_products=off" "bunch fast.charge=1 pC" output.dir=off output.particles=false > off.log
awk '$3 == "fast_mu" { bad = 1 } $3 == "fast" { n = $4; q = $5 } $3 == "hard_mu" { m = $4 }
     END { g = 1 + 500 / 139.57039; e = exp(-50 / (sqrt(g * g - 1) * 40e-12 * 299792458e3)); d = (q - e) / e; if (d < 0) d = -d
           if (bad || n != 20000 || d > 2e-4 || m == 0) { print "  decay_products = off: n = " n ", Q = " q ", expected 20000, " e "  FAILED"; exit 1 }
           print "  decay_products = off: 20000 pions of the charge " q " pC (expected " e "), no muon bunch  ok" }' off/bunches.txt
fails() {  # <label> <text of the message> <override ...>
  lab="$1"; txt="$2"; shift 2
  if "$EXE" "$D" --check "$@" > err.log 2>&1; then echo "  $lab: accepted  FAILED"; exit 1; fi
  grep -q "$txt" err.log || { echo "  $lab: message without '$txt'  FAILED"; cat err.log; exit 1; }
  echo "  $lab: rejected  ok"
}
fails "decay products of protons" "muons (mu -> e nu nu) only" "bunch fast.species=proton" "bunch fast.decay_products=on"
fails "product_lifetime of a muon bunch" "muons of a pion bunch" "bunch fast.species=muon-" "bunch fast.product_lifetime=1 ps"
fails "decay products without decay" "needs decay = on" "bunch fast.decay=off" "bunch fast.decay_products=on"
cd - > /dev/null
rm -rf "$WORK"
echo "pion decay test passed ($BACKEND)"
