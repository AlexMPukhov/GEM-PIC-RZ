# 1D orbit of a heavy test particle in a wake that moves with c (tests/muon.sh, examples/muon_taper).
#   awk -v name=<bunch> -v mc2=<rest energy, MeV> -v sign=<+1|-1> -v k0inv=<lambda0 / 2 pi, um> -v dir=<output dir>
#       [-v from=<step>] [-v out=1] -f muon_orbit.awk <output dir>/bunches.txt
# With z as the independent variable and u = p_z / (M c), v = u / sqrt(1 + u^2):
#   d zeta / dz = 1 - 1 / v,      du / dz = sign (m_e / M) E_z(zeta) / v
# E_z(zeta) on the axis in m_e c omega0 / e, linear interpolation in the table of <dir>/axis_NNNNN.txt; between the
# rows of the steps k and k + 1 of bunches.txt the table of step k is used (the beam is pushed in the fields of the
# level s^0). For a wake that does not change this motion has the invariant
#   H = gamma - u - sign (m_e / M) int E_z d zeta      (the Hamiltonian of the 1D wake for the mass M).
# The orbit starts from <zeta> and the energy of the first row of the bunch with step >= from and is integrated
# (RK4, steps of <= 20 um) to the z of every later row. Prints: number of rows, max |zeta - zeta_ref| [um],
# max |E - E_ref| [MeV], the slip zeta(first) - zeta(last) [um], max E_ref - min E_ref [MeV];
# with out=1 instead the table  z[mm]  zeta  zeta_ref [um]  E  E_ref [MeV].
function load(step,    f, line, a) {
  f = sprintf("%s/axis_%05d.txt", dir, step); nt = 0
  while ((getline line < f) > 0) {
    if (line ~ /^#/) continue
    split(line, a, " ")
    if (nt == 0) z0 = a[1]
    if (nt == 1) dzt = a[1] - z0
    E[nt++] = a[3]
  }
  close(f)
  if (nt < 2) { print "muon_orbit.awk: cannot read " f > "/dev/stderr"; exit 2 }
}
function ez(z,    t, j, w) {
  t = (z - z0) / dzt; j = int(t)
  if (j < 0) j = 0
  if (j > nt - 2) j = nt - 2
  w = t - j
  return (1 - w) * E[j] + w * E[j + 1]
}
function fz(u) { return 1 - sqrt(1 + u * u) / u }
function fu(z, u) { return sign * 0.51099895 / mc2 * ez(z) * sqrt(1 + u * u) / u / k0inv }
$3 == name && $1 >= from + 0 {
  zmm = $2; en = $6; zt = $12
  if (!n++) {
    ze = zt; g = 1 + en / mc2; u = sqrt(g * g - 1)
    zeta0 = zt; emin = emax = en
  } else {
    load(kc)
    L = (zmm - zc) * 1000; ns = int(L / 20) + 1; h = L / ns
    for (i = 0; i < ns; ++i) {
      a1 = fz(u); b1 = fu(ze, u)
      a2 = fz(u + 0.5 * h * b1); b2 = fu(ze + 0.5 * h * a1, u + 0.5 * h * b1)
      a3 = fz(u + 0.5 * h * b2); b3 = fu(ze + 0.5 * h * a2, u + 0.5 * h * b2)
      a4 = fz(u + h * b3); b4 = fu(ze + h * a3, u + h * b3)
      ze += h * (a1 + 2 * a2 + 2 * a3 + a4) / 6; u += h * (b1 + 2 * b2 + 2 * b3 + b4) / 6
    }
  }
  zc = zmm; kc = $1
  er = (sqrt(1 + u * u) - 1) * mc2
  d = zt - ze; if (d < 0) d = -d; if (d > dzmax) dzmax = d
  d = en - er; if (d < 0) d = -d; if (d > demax) demax = d
  if (er < emin) emin = er
  if (er > emax) emax = er
  zlast = zt
  if (out) printf "%10.4f %12.4f %12.4f %12.5f %12.5f\n", zmm, zt, ze, en, er
}
END { if (!out) printf "%d %.4f %.5f %.3f %.5f\n", n, dzmax, demax, zeta0 - zlast, emax - emin }
