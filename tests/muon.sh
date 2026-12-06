#!/bin/sh
# Heavy bunch particles: muons and pions (bunch.species = muon- | muon+ | pion- | pion+, or bunch.mass with
# charge_number) and their decay (bunch.decay).
# 1) tests/muon_wake.deck: cold test bunches of 500 MeV (mu-, mu+, pi-, and the muon given by mass and charge number)
#    behind a weak electron driver in a uniform plasma (linear wake, phase velocity c), 17 cm. Reference: the 1D
#    equations of motion of a particle of the mass M in the on-axis E_z(zeta) of the run (tests/muon_orbit.awk, RK4;
#    the 1D wake Hamiltonian H = gamma - u - (q / M) int E_z d zeta). Checked for every bunch and output step:
#      <zeta>  within 0.2 um    (the muon falls back by 2.65 mm = 13 c/omega_p, through two plasma periods)
#      energy  within 0.02 MeV  (the energy oscillates by ~1 MeV between the accelerating and decelerating phases)
#    and the slip of the muon against (1/beta - 1) z of its initial energy (0.3 %), the opposite energy change of
#    mu+ and mu-, mass + charge_number = the named species, the energy swing ~ 1/M seen through the reference
#    (the electron or proton mass in the reference misses by more than 4 MeV).
# 2) tests/muon_decay.deck: monoenergetic bunches in vacuum over 1 m with decay = on: the charge in bunches.txt
#    against Q0 exp(-z / (beta gamma c tau)) with the PDG lifetimes (and bunch.lifetime), relative 3e-6.
# 3) deck errors: unknown species, decay without a lifetime, lifetime without decay, mass with species.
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
MMU=105.6583755; MPI=139.57039
K0INV=$(awk 'BEGIN { printf "%.8f", 63.0986 / (2 * 3.141592653589793) }')
orbit() {  # <bunch> <rest energy> <sign>
  awk -v name="$1" -v mc2="$2" -v sign="$3" -v k0inv="$K0INV" -v dir=muon -f "$SRC/tests/muon_orbit.awk" muon/bunches.txt
}
last() { awk -v n="$1" -v c="$2" '$3 == n { v = $c } END { print v }' "$3"; }

# ---- 1) orbits in a linear wake
"$EXE" "$SRC/tests/muon_wake.deck" $O > wake.log
grep -q "'mu_a': mu-, Q = 1e-06 pC, E = 500 MeV (gamma 5.7322" wake.log
grep -q "'pi_a': pi-, Q = 1e-06 pC, E = 500 MeV (gamma 4.5824" wake.log
for b in "mu_a $MMU -1" "mu_b $MMU -1" "mu_p $MMU 1" "pi_a $MPI -1" "gen $MMU -1"; do
  set -- $b
  set -- $1 $(orbit $1 $2 $3)
  [ "$2" = 18 ] || { echo "  $1: $2 rows in bunches.txt, expected 18  FAILED"; exit 1; }
  below "$1: max |zeta - zeta_ref| [um] (slip $5 um)" "$3" 0.2
  below "$1: max |E - E_ref| [MeV] (swing $6 MeV)" "$4" 0.02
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
below "mass + charge_number against species = mu- : |dE| [MeV]" \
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
check "pi- without decay: charge after 1 m [pC]" "$(last stable 5 decay/bunches.txt)" 100 1e-9

# ---- 3) deck errors
fails() {  # <label> <text of the message> <override ...>
  lab="$1"; txt="$2"; shift 2
  if "$EXE" "$SRC/tests/muon_decay.deck" --check "$@" > err.log 2>&1; then echo "  $lab: accepted  FAILED"; exit 1; fi
  grep -q "$txt" err.log || { echo "  $lab: message without '$txt'  FAILED"; cat err.log; exit 1; }
  echo "  $lab: rejected  ok"
}
fails "species = muon" "choose one of" "bunch mu.species=muon"
fails "decay of electrons without lifetime" "no built-in lifetime" "bunch stable.species=electron" "bunch stable.decay=on"
fails "lifetime without decay" "only with decay = on" "bunch stable.lifetime=1 ns"
fails "mass with species" "not both" "bunch mu.mass=1 m_mu"
sed 's/species = muon-;  decay = on;/mass = 1 m_mu;  charge_number = 2;/' "$SRC/tests/muon_decay.deck" > z2.deck
if "$EXE" z2.deck --check > err.log 2>&1; then echo "  charge_number = 2: accepted  FAILED"; exit 1; fi
grep -q "must be 1 or -1" err.log && echo "  charge_number = 2: rejected  ok"
sed 's/species = muon-;  decay = on;/mass = 1 m_mu;  charge_number = -1;  decay = on;  lifetime = 2.1969811 us;/' \
  "$SRC/tests/muon_decay.deck" > gen.deck
"$EXE" gen.deck $O output.dir=gen > gen.log
check "mass = 1 m_mu, lifetime = 2.1969811 us: charge after 1 m [pC]" "$(last mu 5 gen/bunches.txt)" "$(expect $MMU 500 658.63838)" 3e-6
cd - > /dev/null
rm -rf "$WORK"
echo "muon test passed ($BACKEND)"
