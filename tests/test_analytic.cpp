// ============================================================================
//  test_analytic.cpp -- checks of the analytic laser pulses (src/analytic_laser.hpp)
//
//  test_analytic                 unit checks:
//    1. pulse along +z against the paraxial Gaussian beam of the grid laser (block 'laser'), written
//       independently with std::complex: E = a0 k g Re[exp(-r^2/(w0^2 q))/q exp(i(k (zeta - zeta_c) + cep))],
//       q = 1 + i (z - z_f)/zR, before, at and behind the focus (curvature, Gouy phase); the analytic pulse is
//       defined by its vector potential, so it differs by the envelope term g'/(k g) (checked as such)
//    2. vacuum Maxwell equations by finite differences: div E, curl E + dB/dt, curl B - dE/dt, div B, relative
//       to k |E|, for a pulse along an oblique direction; first-order paraxial fields leave O(1/(k w0)^2)
//    3. an electron born at rest at t_b inside a side pulse, pushed through the march (analyticStreamPush) in
//       half-cells shorter and longer than the carrier period: final u = -a(t_b) + k^ a(t_b)^2 / 2 (canonical
//       momentum, gamma - u.k^ = 1)
//    4. a relativistic electron crossing a side pulse on the beam list (analyticBeamStep) against an RK4
//       integration of the Lorentz force in the same field with a 100 times smaller step
//  test_analytic map <map_NNNNN.txt> <z_focus> <zeta_center> <waist> <length_1e> <a0>
//    E_x in the x-zeta plane of a grid laser propagated by the code in vacuum against the analytic pulse
//    (code units k0^-1, lambda0 = 0.8 um); relative L2 difference over the map < 3 %
// ============================================================================
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "analytic_laser.hpp"

using namespace gem;
using cd = std::complex<double>;

static int fails = 0;
static void check(bool ok, const char* fmt, double a, double b = 0.0, double c = 0.0) {
  std::printf("%s ", ok ? "OK  " : "FAIL");
  std::printf(fmt, a, b, c);
  std::printf("\n");
  if (!ok) ++fails;
}

static AnalyticPulseV pulse(double k, double a0, double w0, double T, const double f[3], const double kh[3],
                            const double e[3], double t0, double cep) {
  AnalyticPulseV P{};
  P.k = k; P.a0 = a0; P.w0 = w0; P.zR = 0.5 * k * w0 * w0; P.T = T; P.t0 = t0; P.cep = cep;
  double n = std::sqrt(kh[0] * kh[0] + kh[1] * kh[1] + kh[2] * kh[2]);
  for (int i = 0; i < 3; ++i) { P.f[i] = f[i]; P.kh[i] = kh[i] / n; }
  double d = e[0] * P.kh[0] + e[1] * P.kh[1] + e[2] * P.kh[2], p[3], m = 0.0;
  for (int i = 0; i < 3; ++i) { p[i] = e[i] - d * P.kh[i]; m += p[i] * p[i]; }
  for (int i = 0; i < 3; ++i) P.e[i] = p[i] / std::sqrt(m);
  P.b[0] = P.kh[1] * P.e[2] - P.kh[2] * P.e[1];
  P.b[1] = P.kh[2] * P.e[0] - P.kh[0] * P.e[2];
  P.b[2] = P.kh[0] * P.e[1] - P.kh[1] * P.e[0];
  return P;
}
static EB field(const AnalyticPulseV& P, double x, double y, double z, double t, double* a = nullptr) {
  EB F{};
  analyticPulse(P, x, y, z, t, F, a);
  return F;
}

// grid-laser formula (pulse along +z, linear along x): E_x
static double gridLaser(double k, double a0, double w0, double L, double zf, double zc, double cep, double r,
                        double z, double zeta) {
  const double zR = 0.5 * k * w0 * w0, d = zeta - zc;
  const cd q(1.0, (z - zf) / zR);
  const cd T = std::exp(-r * r / (w0 * w0) / q) / q;
  return (a0 * k * std::exp(-d * d / (L * L)) * T * std::exp(cd(0.0, k * d + cep))).real();
}

static int unit() {
  // 1. against the grid laser
  {
    const double k = 1.0, a0 = 0.5, w0 = 12.0, L = 60.0, zf = 100.0, zc = 300.0, cep = 0.7;
    const double f[3] = {0, 0, zf}, kh[3] = {0, 0, 1}, e[3] = {1, 0, 0};
    const AnalyticPulseV P = pulse(k, a0, w0, L, f, kh, e, zf - zc, cep);
    for (double z : {0.0, 100.0, 250.0}) {
      double s2 = 0, n2 = 0, emax = 0;
      for (double zeta = zc - 2 * L; zeta <= zc + 2 * L; zeta += 0.05)
        for (double r = 0; r <= 2.5 * w0 * std::sqrt(1 + std::pow((z - zf) / P.zR, 2)); r += 0.5) {
          const double g = gridLaser(k, a0, w0, L, zf, zc, cep, r, z, zeta);
          const EB F = field(P, r, 0.0, z, z - zeta);
          // envelope term of the vector-potential definition: E_A - E_grid = a0 g' sin(...) (on the axis at focus)
          s2 += (F.Ex - g) * (F.Ex - g); n2 += g * g;
          emax = std::max(emax, std::fabs(F.Ex - g));
        }
      const double rel = std::sqrt(s2 / n2);
      // expected rms of the envelope term: 1/(k L) (int g'^2 / int k^2 g^2)
      check(rel < 1.5 / (k * L), "pulse along z vs grid-laser formula at z - z_f = %+5.0f: rms difference %.2e "
            "(envelope term 1/(k L) = %.2e)", z - zf, rel, 1.0 / (k * L));
    }
    // long envelope: the difference must fall as 1/L
    const AnalyticPulseV Q = pulse(k, a0, w0, 10 * L, f, kh, e, zf - zc, cep);
    double s2 = 0, n2 = 0;
    for (double zeta = zc - 2 * L; zeta <= zc + 2 * L; zeta += 0.05)
      for (double r = 0; r <= 2.5 * w0; r += 0.5) {
        const double g = gridLaser(k, a0, w0, 10 * L, zf, zc, cep, r, 30.0, zeta);
        const EB F = field(Q, r, 0.0, 30.0, 30.0 - zeta);
        s2 += (F.Ex - g) * (F.Ex - g); n2 += g * g;
      }
    check(std::sqrt(s2 / n2) < 1.5 / (10 * k * L), "envelope 10x longer: rms difference %.2e (1/(k L) = %.2e)",
          std::sqrt(s2 / n2), 1.0 / (10 * k * L));
  }
  // 2. Maxwell equations (oblique pulse), residuals relative to k |E|_max
  double resPrev = 0.0;
  for (double w0 : {2.0 * 2 * M_PI / 3.0, 4.0 * 2 * M_PI / 3.0}) {
    const double k = 3.0, a0 = 0.1, T = 15.0;
    const double f[3] = {1.0, -2.0, 3.0}, kh[3] = {0.6, 0.0, 0.8}, e[3] = {0.0, 1.0, 0.0};
    const AnalyticPulseV P = pulse(k, a0, w0, T, f, kh, e, 0.0, 0.3);
    const double h = 1e-4, E0 = a0 * k;
    double rmax = 0.0;
    for (int s = 0; s < 4000; ++s) {  // points around the focus and the peak
      const double u1 = std::sin(1.3 * s), u2 = std::cos(2.1 * s), u3 = std::sin(0.7 * s + 1), u4 = std::cos(0.37 * s);
      const double x = f[0] + 0.8 * w0 * u1, y = f[1] + 0.8 * w0 * u2, z = f[2] + 0.8 * w0 * u3;
      const double l = (x - f[0]) * P.kh[0] + (y - f[1]) * P.kh[1] + (z - f[2]) * P.kh[2];
      const double t = l + T * u4;
      auto d = [&](int c, int comp) {  // d/dx_c of component comp (0..5), c = 3: d/dt
        double dx[4] = {0, 0, 0, 0};
        dx[c] = h;
        const EB a = field(P, x + dx[0], y + dx[1], z + dx[2], t + dx[3]);
        const EB b = field(P, x - dx[0], y - dx[1], z - dx[2], t - dx[3]);
        const double va[6] = {a.Ex, a.Ey, a.Ez, a.Bx, a.By, a.Bz}, vb[6] = {b.Ex, b.Ey, b.Ez, b.Bx, b.By, b.Bz};
        return (va[comp] - vb[comp]) / (2 * h);
      };
      const double divE = d(0, 0) + d(1, 1) + d(2, 2), divB = d(0, 3) + d(1, 4) + d(2, 5);
      const double fx = d(1, 2) - d(2, 1) + d(3, 3), fy = d(2, 0) - d(0, 2) + d(3, 4), fz = d(0, 1) - d(1, 0) + d(3, 5);
      const double ax = d(1, 5) - d(2, 4) - d(3, 0), ay = d(2, 3) - d(0, 5) - d(3, 1), az = d(0, 4) - d(1, 3) - d(3, 2);
      const double r = std::max({std::fabs(divE), std::fabs(divB), std::sqrt(fx * fx + fy * fy + fz * fz),
                                 std::sqrt(ax * ax + ay * ay + az * az)}) / (k * E0);
      rmax = std::max(rmax, r);
    }
    const double eps = 1.0 / (k * w0);
    check(rmax < 2.0 * eps * eps, "Maxwell residual (div E, div B, Faraday, Ampere) / (k E0) = %.2e at w0 = %.0f "
          "wavelengths, (k w0)^-2 = %.2e", rmax, w0 * k / (2 * M_PI), eps * eps);
    if (resPrev > 0) check(resPrev / rmax > 3.0, "residual falls as (k w0)^-2: ratio %.2f for w0 x 2 (expected 4)",
                           resPrev / rmax);
    resPrev = rmax;
  }
  // 3. drift of an electron born at rest: pulse along x, E along z (k = 3: lambda0/3), focus at the origin
  {
    const double k = 3.0, a0 = 0.05, w0 = 6.0, T = 8.0, zeta0 = 200.0;
    const double f[3] = {0, 0, 0}, kh[3] = {1, 0, 0}, e[3] = {0, 0, 1};
    const AnalyticPulseV P = pulse(k, a0, w0, T, f, kh, e, -zeta0, 0.4);
    AnalyticV A;
    A.n = 1; A.p = &P; A.spp = 32;
    for (double h : {0.5, 3.0}) {  // half-cell shorter / longer than the period 2.09
      double emax = 0.0;
      int nb = 0;
      for (double tb = -zeta0 - 2.0 * T; tb <= -zeta0 + 2.0 * T; tb += 0.173) {
        double a[3] = {0, 0, 0};
        (void)field(P, 0.0, 0.0, 0.0, tb, a);
        Particle p{};
        p.qm = -1.0; p.z = 0.0; p.zeta = -tb;  // t = z - zeta
        // the march: the rest of the half-cell, then whole half-cells until the pulse has passed
        double zn = std::floor(p.zeta / h) * h;
        while (p.zeta > -zeta0 - 6 * T + 0.0 && p.z - p.zeta < -zeta0 + 6 * T) {
          const double hl = p.zeta - zn;
          const double g = gammaOf(p), dt = hl * g / (g - p.uz);
          int ns = analyticSubsteps(A, p.x, p.y, p.z, p.z - p.zeta, dt, p.ux / g, p.uy / g, p.uz / g);
          if (ns < 1) ns = 1;
          StreamResult o;
          analyticStreamPush(A, p, EB{}, hl, ns, 1e300, 0.0, o);
          p.x += o.vx * o.dt; p.y += o.vy * o.dt; p.z += o.vz * o.dt;
          p.ux = o.ux; p.uy = o.uy; p.uz = o.uz;
          p.zeta = zn;
          zn -= h;
        }
        // plane wave: canonical momentum u_perp + a = 0 and gamma - u.k^ = 1 (born at rest) give u = -a + k^ a^2 / 2
        const double a2 = 0.5 * (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]);
        const double err = std::sqrt(std::pow(p.ux + a[0] - a2 * P.kh[0], 2) + std::pow(p.uy + a[1] - a2 * P.kh[1], 2) +
                                     std::pow(p.uz + a[2] - a2 * P.kh[2], 2));
        emax = std::max(emax, err);
        ++nb;
      }
      check(emax < 5e-3 * a0, "born at rest, %3.0f birth times, half-cell %.1f (period 2.09): max |u + a(t_b) - k^ a(t_b)^2/2| = "
            "%.2e a0", nb, h, emax / a0);
    }
  }
  // tag of a freed electron: the pulse with the largest |E| at the birth point (two spots 20 apart along z)
  {
    const double f1[3] = {0, 0, 0}, f2[3] = {0, 0, 20}, kh[3] = {1, 0, 0}, e[3] = {0, 1, 0};
    const AnalyticPulseV Pp[2] = {pulse(3.0, 0.01, 2.0, 5.0, f1, kh, e, 0.0, 0.0),
                                  pulse(3.0, 0.01, 2.0, 5.0, f2, kh, e, 0.0, 0.0)};
    AnalyticV A;
    A.n = 2; A.p = Pp;
    const int a = analyticStrongest(A, 0.1, 0.2, 0.5, 0.05), b = analyticStrongest(A, 0.1, 0.2, 19.0, 0.05),
              c = analyticStrongest(A, 0.1, 0.2, 10.0, 200.0);
    check(a == 1 && b == 2 && c == 0, "tag of the freed electron: pulse %.0f at spot 1, %.0f at spot 2, %.0f far from both",
          a, b, c);
  }
  // 4. relativistic electron crossing a side pulse on the beam list vs RK4
  {
    const double k = 3.0, a0 = 0.5, w0 = 5.0, T = 6.0;
    const double f[3] = {0.3, 0.0, 50.0}, kh[3] = {1, 0, 0}, e[3] = {0, 1, 0.3};
    const AnalyticPulseV P = pulse(k, a0, w0, T, f, kh, e, 50.0 - 10.0, 0.0);  // peak at the focus at t = 40
    AnalyticV A;
    A.n = 1; A.p = &P; A.spp = 32;
    for (int c = 0; c < 4; ++c) {
      const int vay = c % 2;
      const double uz0 = c < 2 ? 20.0 : 1.2;  // also slow (v_z = 0.77): many periods of the pulse during the crossing
      Particle p{};
      p.qm = -1.0; p.uz = uz0; p.ux = 0.5; p.z = 0.0; p.zeta = 10.0;  // reaches z = 50 near t = 40
      const double dz = 10.0;
      int handled = 0;
      for (int s = 0; s < 10; ++s) {
        if (analyticBeamStep(A, p, EB{}, dz, vay)) { ++handled; continue; }
        const double gm = gammaOf(p), dt = dz / (p.uz / gm);  // no pulse: the ordinary push in zero field
        p.x += p.ux / gm * dt; p.y += p.uy / gm * dt; p.zeta += (p.uz / gm - 1.0) * dt; p.z += dz;
      }
      // RK4 in t with dt from the same start
      double y[6] = {0.0, 0.0, 0.0, 0.5, 0.0, uz0};  // x y z ux uy uz
      const double tz = 0.0 - 10.0;                   // t = z - zeta
      double t = tz;
      auto rhs = [&](double tt, const double* s, double* d) {
        const double g = std::sqrt(1 + s[3] * s[3] + s[4] * s[4] + s[5] * s[5]);
        const EB F = field(P, s[0], s[1], s[2], tt);
        const double vx = s[3] / g, vy = s[4] / g, vz = s[5] / g;
        d[0] = vx; d[1] = vy; d[2] = vz;
        d[3] = -(F.Ex + vy * F.Bz - vz * F.By);
        d[4] = -(F.Ey + vz * F.Bx - vx * F.Bz);
        d[5] = -(F.Ez + vx * F.By - vy * F.Bx);
      };
      const double dt = 1e-3;
      while (y[2] < 100.0) {
        double k1[6], k2[6], k3[6], k4[6], s[6];
        const double h = std::min(dt, (100.0 - y[2]) * std::sqrt(1 + y[3] * y[3] + y[4] * y[4] + y[5] * y[5]) / y[5]);
        rhs(t, y, k1);
        for (int i = 0; i < 6; ++i) s[i] = y[i] + 0.5 * h * k1[i];
        rhs(t + 0.5 * h, s, k2);
        for (int i = 0; i < 6; ++i) s[i] = y[i] + 0.5 * h * k2[i];
        rhs(t + 0.5 * h, s, k3);
        for (int i = 0; i < 6; ++i) s[i] = y[i] + h * k3[i];
        rhs(t + h, s, k4);
        for (int i = 0; i < 6; ++i) y[i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
        t += h;
        if (h < dt) break;
      }
      const double du = std::sqrt(std::pow(y[3] - 0.5, 2) + y[4] * y[4] + std::pow(y[5] - uz0, 2));
      const double err = std::sqrt(std::pow(p.ux - y[3], 2) + std::pow(p.uy - y[4], 2) + std::pow(p.uz - y[5], 2));
      const double ex = std::sqrt(std::pow(p.x - y[0], 2) + std::pow(p.y - y[1], 2));
      check(handled > 0 && err < 2e-3 * a0,
            "beam electron, u_z = %4.1f, through a side pulse: |u - u_RK4| = %.2e a0 (net kick %.2e a0)",
            uz0, err / a0, du / a0);
      check(ex < 3e-3, "  position at z = 100: |x - x_RK4| = %.2e k0^-1 (Vay %.0f)", ex, double(vay));
    }
  }
  return fails;
}

// E_x map of the code (grid laser in vacuum) against the analytic pulse
static int mapCheck(int argc, char** argv) {
  if (argc < 8) { std::fprintf(stderr, "usage: test_analytic map <map> <z_focus> <zeta_c> <w0> <L> <a0>\n"); return 2; }
  const double zf = std::atof(argv[3]), zc = std::atof(argv[4]), w0 = std::atof(argv[5]), L = std::atof(argv[6]),
               a0 = std::atof(argv[7]);
  const double um = 0.8 / (2 * M_PI);  // k0^-1 in um
  std::ifstream in(argv[2]);
  std::string line;
  double z = 0.0;
  std::getline(in, line);  // # ... (z = <mm> mm, ...)
  const size_t pz = line.find("(z = ");
  if (pz == std::string::npos) { std::fprintf(stderr, "no z in the header\n"); return 2; }
  z = std::atof(line.c_str() + pz + 5) * 1e3 / um;
  const double f[3] = {0, 0, zf}, kh[3] = {0, 0, 1}, e[3] = {1, 0, 0};
  const AnalyticPulseV P = pulse(1.0, a0, w0, L, f, kh, e, zf - zc, 0.0);
  double s2 = 0, n2 = 0;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream ss(line);
    double zeta, x, Ex;
    ss >> zeta >> x >> Ex;
    zeta /= um; x /= um;
    const EB F = field(P, x, 0.0, z, z - zeta);
    s2 += (Ex - F.Ex) * (Ex - F.Ex); n2 += F.Ex * F.Ex;
  }
  const double rel = std::sqrt(s2 / std::max(n2, 1e-300));
  std::printf("%s grid laser propagated in vacuum to z - z_f = %+.1f k0^-1 (zR = %.1f) vs analytic pulse: E_x "
              "map rms difference %.2e (tolerance 3e-2)\n", rel < 0.03 ? "OK  " : "FAIL", z - zf, P.zR, rel);
  return rel < 0.03 ? 0 : 1;
}

int main(int argc, char** argv) {
  if (argc > 1 && std::string(argv[1]) == "map") return mapCheck(argc, argv);
  const int f = unit();
  std::printf(f ? "test_analytic: %d FAILED\n" : "test_analytic: all passed\n", f);
  return f ? 1 : 0;
}
