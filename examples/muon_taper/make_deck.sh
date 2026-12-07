#!/bin/sh
# Deck generator: a muon bunch behind an electron driver in a plasma whose density falls along z so that the slow
# muon stays at a fixed phase of the wake (see README.md).
#   sh make_deck.sh taper   > taper.deck      # n(z) = n0 (xi0 / xi(z))^2
#   sh make_deck.sh uniform > uniform.deck    # the same, constant density
# The driver moves with c, so the wake does too. A muon with gamma(z) = gamma0 + a z falls back by
#   xi(z) - xi0 = int_0^z (1/beta - 1) dz' = [sqrt(gamma^2 - 1) - gamma]_(gamma0)^(gamma(z)) / a
#              ~ (1 / (2 a)) (1 / gamma0 - 1 / gamma(z)),
# and the wake phase k_p(z) xi(z) at the muon stays constant for n(z) = n0 (xi0 / xi(z))^2.
# Parameters (environment variables, defaults in brackets):
#   N0      plasma density at z = 0 [1e15] cm^-3
#   XI0     distance of the muon behind the driver centre at z = 0 [9900] um
#   GRAD    design gradient e E_z at the muon [0.5] GV/m  (a = GRAD / m_mu c^2)
#   EKIN    initial kinetic energy of the muon [500] MeV
#   LEN     plasma length [0.5] m
#   DZ      step along z [2] mm
#   QD, ED, SZD, SRD, EMD   driver: charge [5] nC, energy [1] GeV, sigma_z [70.4] um (8.5 kA), sigma_r [168] um,
#                           normalized emittance [50] um
#   SPECIES muon- | muon+ | pion- | pion+ [muon-],  DECAY on | off [off]
#   QW      charge of the witness [1] fC (a test bunch)
#   EVERY   output every so many steps [5];  NAME  output directory [taper | uniform]
MODE=${1:-taper}
awk -v mode="$MODE" -v n0="${N0:-1e15}" -v xi0="${XI0:-9900}" -v grad="${GRAD:-0.5}" -v ekin="${EKIN:-500}" \
    -v len="${LEN:-0.5}" -v dz="${DZ:-2}" -v qd="${QD:-5}" -v ed="${ED:-1}" -v szd="${SZD:-70.4}" -v srd="${SRD:-168}" \
    -v emd="${EMD:-50}" -v species="${SPECIES:-muon-}" -v decay="${DECAY:-off}" -v every="${EVERY:-5}" \
    -v qw="${QW:-1}" -v name="${NAME:-$MODE}" 'BEGIN {
  pi = 3.141592653589793
  mc2 = (species ~ /^pi/) ? 139.57039 : 105.6583755
  kp = 5.31409e9 / sqrt(n0)                       # c / omega_p [um]
  g0 = 1 + ekin / mc2; a = grad * 1e3 / mc2       # d gamma / dz [1/m]
  gend = g0 + a * len
  slip = (sqrt(gend * gend - 1) - gend - sqrt(g0 * g0 - 1) + g0) / a * 1e6     # [um]
  xiend = (mode == "taper") ? xi0 + slip : xi0 + (g0 / sqrt(g0 * g0 - 1) - 1) * len * 1e6
  zd = xiend + 12 * kp + 5 * kp                   # driver position: muon end + margin behind + 5 c/omega_p ahead
  win = zd + 5 * kp
  printf "# GEM-PIC-RZ deck made by examples/muon_taper/make_deck.sh %s\n", mode
  printf "# n0 = %g cm^-3 (c/omega_p = %.2f um), %s of %g MeV (gamma0 = %.4f) at xi0 = %g um behind the driver,\n", n0, kp, species, ekin, g0, xi0
  printf "# design gradient %g GV/m (d gamma / dz = %.4f / m): gamma = %.4f after %g m, slip %.1f um\n", grad, a, gend, len, slip
  printf "grid {\n  lambda0 = %.4f um            # code units only: lambda_p / 20 at n0\n  m_max = 0\n", 2 * pi * kp / 20
  printf "  radial_grid = uniform;  dr = %.3f um;  r_max = %.2f um      # 0.1 and 8 c/omega_p\n", 0.1 * kp, 8 * kp
  printf "  dzeta = %.4f um;  window_length = %.1f um                   # c/omega_p / 20\n", kp / 20, win
  printf "  dz = %g mm;  z_end = %g m\n}\n", dz, len
  printf "plasma {\n  density = %g cm^-3\n  r_max = %.2f um;  ppc_r = 4;  ppc_phi = 1\n", n0, 7 * kp
  if (mode == "taper") {
    np = 100; zs = ""; vs = ""
    for (j = 0; j <= np; ++j) {
      z = len * j / np; g = g0 + a * z
      xi = xi0 + (sqrt(g * g - 1) - g - sqrt(g0 * g0 - 1) + g0) / a * 1e6
      zs = zs sprintf("%s%.6g", j ? ", " : "", z * 1e3); vs = vs sprintf("%s%.6f", j ? ", " : "", (xi0 / xi) ^ 2)
    }
    printf "  # n(z) / n0 = (xi0 / xi(z))^2, xi(z) = xi0 + int (1/beta - 1) dz for gamma = gamma0 + a z\n"
    printf "  z_points = %s mm\n  z_values = %s\n", zs, vs
  }
  printf "}\n"
  printf "bunch driver {\n  charge = %g nC;  energy = %g GeV;  sigma_z = %g um;  sigma_x = %g um;  emittance_x = %g um\n", qd, ed, szd, srd, emd
  printf "  zeta_center = %.1f um;  macroparticles = 100000\n}\n", zd
  printf "bunch witness {\n  species = %s;  decay = %s;  decay_products = off;  charge = %g fC;  energy = %g MeV\n", species, decay, qw, ekin
  printf "  sigma_z = %.2f um;  sigma_x = %.2f um;  emittance_x = 1 um\n", 0.1 * kp, 0.2 * kp
  printf "  zeta_center = %.1f um;  macroparticles = 4000\n}\n", zd - xi0
  printf "numerics { beam_dz_max = 0.25 mm }\n"
  printf "output { dir = %s;  every = %d;  maps = false;  particles = false }\n", name, every
}'
