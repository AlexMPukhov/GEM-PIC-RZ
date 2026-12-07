#!/bin/sh
# Heavy bunch particles: muons and pions (bunch.species = muon- | muon+ | pion- | pion+), any charge-to-mass ratio
# (bunch.particle.mass with bunch.particle.charge, the charge of one particle in e) and the decay (bunch.decay, bunch.lifetime;
# on by default for muons and pions).
# 1) tests/muon_wake.deck: cold test bunches of gamma = 5.73 (mu-, mu+, pi- of 500 MeV, the muon given by mass and
#    charge number, fully stripped carbon C6+ of 52.9 GeV, antiprotons of 4.44 GeV)
#    behind a weak electron driver in a uniform plasma (linear wake, phase velocity c), 17 cm. Reference: the 1D
#    equations of motion of a particle of the mass M in the on-axis E_z(zeta) of the run (tests/muon_orbit.awk, RK4;
#    the 1D wake Hamiltonian H = gamma - u - (q / M) int E_z d zeta). Checked for every bunch and output step:
#      <zeta>  within 0.2 um    (the muon falls back by 2.65 mm = 13 c/omega_p, through two plasma periods)
#      energy  within 0.02 MeV  (the energy oscillates by ~1 MeV between the accelerating and decelerating phases;
#                               C6+: 6 MeV, within 0.12 MeV; with the charge +e in the reference it misses by > 4 MeV)
#    and the slip of the muon against (1/beta - 1) z of its initial energy (0.3 %), the opposite energy change of
#    mu+ and mu-, mass + particle.charge = the named species, the energy swing ~ 1/M seen through the reference
#    (the electron or proton mass in the reference misses by more than 4 MeV).
# 2) tests/muon_decay.deck: monoenergetic bunches in vacuum over 1 m (decay on by default): the charge in
#    bunches.txt against Q0 exp(-z / (beta gamma c tau)) with the PDG lifetimes (and bunch.lifetime), relative 3e-6;
#    decay = off keeps the charge.
# 3) deck errors: unknown species, decay without a lifetime, mass with species, particle.charge with species or zero,
#    radiation reaction with a multiply charged particle.
# usage: sh tests/muon.sh <gempic_rz> [backend]
set -e
abspath() { (cd "$(dirname "$1")" && echo "$(pwd)/$(basename "$1")"); }
EXE=$(abspath "$1"); BACKEND=${2:-openmp}
SRC=$(cd "$(dirname "$0")/.." && pwd)
WORK=$(mktemp -d)
cd "$WORK"
below() {  # <label> <value> <limit>
  if awk -v v="$2" -v l="$3" 'BEGIN { exit !(v + 0 <= l + 0) }'; then echo "  $1 = $2 (<= $3)  ok"
  else echo "  $1 = $2, expected <= $3  FAILED"; exit 1; fi
}
check() {  # <label> <value> <expected> <relative tolerance>
  if awk -v v="$2" -v e="$3" -v t="$4" 'BEGIN { d = (v - e) / e; if (d < 0) d = -d; exit !(d <= t) }'; then
    echo "  $1 = $2 (expected $3)  ok"
  else
    echo "  $1 = $2, expected $3 +- $4 (relative)  FAILED"; exit 1
  fi
}
O="numerics.backend=$BACKEND"
MMU=105.6583755; MPI=139.57039; MPB=938.27208816
MC6=$(awk 'BEGIN { printf "%.5f", 11.9967085 * 931.49410242 }')
K0INV=$(awk 'BEGIN { printf "%.8f", 63.0986 / (2 * 3.141592653589793) }')
orbit() {  # <bunch> <rest energy> <sign>
  awk -v name="$1" -v mc2="$2" -v sign="$3" -v k0inv="$K0INV" -v dir=muon -f "$SRC/tests/muon_orbit.awk" muon/bunches.txt
}
last() { awk -v n="$1" -v c="$2" '$3 == n { v = $c } END { print v }' "$3"; }

# ---- 1) orbits in a linear wake
"$EXE" "$SRC/tests/muon_wake.deck" $O > wake.log
grep -q "'mu_a': mu-, Q = 1e-06 pC, E = 500 MeV (gamma 5.7322" wake.log
grep -q "'pi_a': pi-, Q = 1e-06 pC, E = 500 MeV (gamma 4.5824" wake.log
grep -q "'c6': particles (21868.7 m_e, +6 e), Q = 1e-06 pC, E = 52882 MeV (gamma 5.7322" wake.log
for b in "mu_a $MMU -1 0.02" "mu_b $MMU -1 0.02" "mu_p $MMU 1 0.02" "pi_a $MPI -1 0.02" "gen $MMU -1 0.02" \
         "c6 $MC6 6 0.12" "pbar $MPB -1 0.02"; do
  set -- $b
  TOL=$4
  set -- $1 $(orbit $1 $2 $3)
  [ "$2" = 18 ] || { echo "  $1: $2 rows in bunches.txt, expected 18  FAILED"; exit 1; }
  below "$1: max |zeta - zeta_ref| [um] (slip $5 um)" "$3" 0.2
  below "$1: max |E - E_ref| [MeV] (swing $6 MeV)" "$4" $TOL
  below "$1: energy swing of the reference > 0.5 MeV: 0.5 / swing" "$(awk -v s="$6" 'BEGIN { printf "%.3f", 0.5 / s }')" 1
done
SLIP=$(orbit mu_a $MMU -1 | awk '{ print $4 }')
REF=$(awk -v m=$MMU 'BEGIN { g = 1 + 500 / m; printf "%.3f", (1 / sqrt(1 - 1 / (g * g)) - 1) * 170000 }')
check "mu_a: slip over 170 mm [um] against (1/beta - 1) z" "$SLIP" "$REF" 0.003
below "reference with the electron mass: 4 MeV / max |E - E_ref|" \
  "$(orbit mu_a 0.51099895 -1 | awk '{ printf "%.3f", 4 / $3 }')" 1
below "reference with the proton mass: 4 MeV / max |E - E_ref|" \
  "$(orbit mu_a 938.27208816 -1 | awk '{ printf "%.3f", 4 / $3 }')" 1
# mu+ and mu- started at the same phase: opposite energy change at the first maximum (step 5)
DM=$(awk '$1 == 5 && $3 == "mu_a" { print $6 - 500 }' muon/bunches.txt)
DP=$(awk '$1 == 5 && $3 == "mu_p" { print $6 - 500 }' muon/bunches.txt)
check "energy change at 5 cm: mu+ / mu-" "$(awk -v a="$DP" -v b="$DM" 'BEGIN { printf "%.4f", a / b }')" -1 0.03
# arbitrary charge-to-mass ratio: C6+ at the gamma and phase of mu+ gains six times the energy
below "C6+, reference with the charge +e: 4 MeV / max |E - E_ref|" \
  "$(orbit c6 $MC6 1 | awk '{ printf "%.3f", 4 / $3 }')" 1
DC=$(awk '$1 == 0 && $3 == "c6" { e0 = $6 } $1 == 5 && $3 == "c6" { print $6 - e0 }' muon/bunches.txt)
check "energy change at 5 cm: C6+ / mu+" "$(awk -v a="$DC" -v b="$DP" 'BEGIN { printf "%.4f", a / b }')" 6 0.03
below "particle.mass + particle.charge against species = mu- : |dE| [MeV]" \
  "$(awk -v a="$(last gen 6 muon/bunches.txt)" -v b="$(last mu_b 6 muon/bunches.txt)" 'BEGIN { d = a - b; if (d < 0) d = -d; print d }')" 0.002

# ---- 2) decay
"$EXE" "$SRC/tests/muon_decay.deck" $O > decay.log
grep -q "decay: c tau = 658.638 m, decay length gamma beta c tau = 3717.57 m" decay.log
grep -q "decay: c tau = 7.8045 m, decay length gamma beta c tau = 119.386 m" decay.log
expect() {  # <rest energy> <kinetic energy> <c tau [m]>: 100 pC exp(-1 m / (beta gamma c tau))
  awk -v m="$1" -v e="$2" -v ct="$3" 'BEGIN { g = 1 + e / m; printf "%.4f", 100 * exp(-1 / (sqrt(g * g - 1) * ct)) }'
}
[ "$(last mu 2 decay/bunches.txt)" = 1000.00000 ]
check "mu- 500 MeV: charge after 1 m [pC]" "$(last mu 5 decay/bunches.txt)" "$(expect $MMU 500 658.63838)" 3e-6
check "pi- 2 GeV: charge after 1 m [pC]" "$(last pi 5 decay/bunches.txt)" "$(expect $MPI 2000 7.80450)" 3e-6
check "pi+ 2 GeV, lifetime = 2 ns: charge after 1 m [pC]" "$(last pi_2ns 5 decay/bunches.txt)" "$(expect $MPI 2000 0.599584916)" 3e-6
check "pi- with decay = off: charge after 1 m [pC]" "$(last stable 5 decay/bunches.txt)" 100 1e-9

# ---- 3) deck errors
fails() {  # <label> <text of the message> <override ...>
  lab="$1"; txt="$2"; shift 2
  if "$EXE" "$SRC/tests/muon_decay.deck" --check "$@" > err.log 2>&1; then echo "  $lab: accepted  FAILED"; exit 1; fi
  grep -q "$txt" err.log || { echo "  $lab: message without '$txt'  FAILED"; cat err.log; exit 1; }
  echo "  $lab: rejected  ok"
}
fails "species = muon" "choose one of" "bunch mu.species=muon"
fails "decay of electrons without lifetime" "no built-in lifetime" "bunch stable.species=electron" "bunch stable.decay=on"
fails "particle.charge with species" "goes with 'particle.mass'" "bunch mu.particle.charge=2"
fails "mass with species" "not both" "bunch mu.particle.mass=1 m_mu"
sed 's/species = muon-;/particle.mass = 1 m_mu;  particle.charge = 0;/' "$SRC/tests/muon_decay.deck" > z0.deck
if "$EXE" z0.deck --check > err.log 2>&1; then echo "  particle.charge = 0: accepted  FAILED"; exit 1; fi
grep -q "must not be zero" err.log && echo "  particle.charge = 0: rejected  ok"
sed 's/species = muon-;/particle.mass = 4.001506 u;  particle.charge = 2;/' "$SRC/tests/muon_decay.deck" > z2.deck
"$EXE" z2.deck --check > z2.log 2>&1 || { echo "  particle.charge = 2: rejected  FAILED"; cat z2.log; exit 1; }
grep -q "+2 e), Q = 100 pC" z2.log && echo "  particle.charge = 2 (alpha particles): accepted  ok"
if "$EXE" z2.deck --check numerics.radiation_reaction=classical > err.log 2>&1; then
  echo "  radiation reaction with particle.charge = 2: accepted  FAILED"; exit 1; fi
grep -q "charge +e or -e only" err.log && echo "  radiation reaction with particle.charge = 2: rejected  ok"
# the switch: decay = off for the muon, decay = on for the pion that the deck keeps stable
"$EXE" "$SRC/tests/muon_decay.deck" $O "bunch mu.decay=off" "bunch stable.decay=on" output.dir=sw > sw.log
check "mu- with decay = off: charge after 1 m [pC]" "$(last mu 5 sw/bunches.txt)" 100 1e-9
check "pi- with decay = on: charge after 1 m [pC]" "$(last stable 5 sw/bunches.txt)" "$(expect $MPI 2000 7.80450)" 3e-6
sed 's/species = muon-;/particle.mass = 1 m_mu;  particle.charge = -1;  lifetime = 2.1969811 us;/' \
  "$SRC/tests/muon_decay.deck" > gen.deck
"$EXE" gen.deck $O output.dir=gen > gen.log
check "particle.mass = 1 m_mu, lifetime = 2.1969811 us: charge after 1 m [pC]" "$(last mu 5 gen/bunches.txt)" "$(expect $MMU 500 658.63838)" 3e-6
# openPMD file of the alpha particles: charge 2 e, mass, weighting = number of real particles = Q / (2 e)
if python3 -c "import numpy, h5py" 2>/dev/null; then
  "$EXE" z2.deck $O "bunch mu.energy=40 GeV" grid.z_end=4cm output.every=1 output.particles=true output.format=openpmd output.dir=op > op.log
  python3 - <<'EOF'
import h5py, numpy as np
e, u = 1.602176634e-19, 1.66053906660e-27
f = h5py.File("op/openpmd/openpmd_2.h5", "r")
s = f["/data/2/particles/mu"]
q = s["charge"].attrs["value"] * s["charge"].attrs["unitSI"]
m = s["mass"].attrs["value"] * s["mass"].attrs["unitSI"]
w = s["weighting"][()].sum()
assert abs(q / e - 2) < 1e-12, q / e
assert abs(m / u / 4.001506 - 1) < 1e-9, m / u
assert abs(w * q / 100e-12 - 1) < 1e-4, w * q
print("  openPMD, alpha particles: charge = %.6g e, mass = %.7g u, sum(weighting) x charge = %.6g pC  ok" % (q / e, m / u, w * q * 1e12))
EOF
fi
cd - > /dev/null
rm -rf "$WORK"
echo "muon test passed ($BACKEND)"
