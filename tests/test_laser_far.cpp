// ============================================================================
//  test_laser_far.cpp -- the propagated field of a file laser at every radius, also far from the axis
//
//  test_laser_far <far.h5>      (files: tests/lasy_files.py)
//    The file holds, at the focus z = 0, the envelope modes
//        a_k(r, t) = c_k (r / w)^|k| exp(-r^2 / w^2) exp(-t^2 / T^2),   c_0 = 1, c_1 = 0.25, c_-1 = 0.75, c_2 = 0.5
//    with w = 8 um, T = 20 fs, up to r = 40 um. LaserFileField propagates it by one Rayleigh length z_R towards and
//    away from the focus, and by z_R in a uniform plasma. The reference is the exact angular spectrum, evaluated
//    independently: the Hankel transform of each mode is known in closed form,
//        F(kappa) = w^-|k| kappa^|k| (w^2/2)^(|k|+1) exp(-kappa^2 w^2 / 4),
//    and the integral over kappa is done with Gauss-Legendre panels, the one over omega with the trapezoid
//    (spectrally accurate for a Gaussian). Printed per range of r: max |R - R_ref| / max |R_ref|, for every order.
//    Two limits: everywhere (dr / w)^2 (the reader interpolates the file linearly in r^2: second order in the dr of the
//    file); and where the reference is below 1e-9 of the peak, 1e-7 (no background far from the pulse).
//    r_need: the largest radius of the run given to the reader (the file radius, and twice the file radius).
// ============================================================================
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "laser_file.hpp"

using namespace gem;

namespace {
const cd I_(0.0, 1.0);
// nodes and weights of Gauss-Legendre quadrature on [-1, 1]
void gaussLegendre(int n, std::vector<double>& x, std::vector<double>& w) {
  x.resize(n);
  w.resize(n);
  for (int i = 0; i < n; ++i) {
    double z = std::cos(PI * (i + 0.75) / (n + 0.5)), d = 1.0;
    for (int it = 0; it < 50; ++it) {
      double p0 = 1.0, p1 = z;
      for (int k = 2; k <= n; ++k) { const double p2 = ((2 * k - 1) * z * p1 - (k - 1) * p0) / k; p0 = p1; p1 = p2; }
      d = n * (z * p1 - p0) / (z * z - 1.0);
      const double dz = p1 / d;
      z -= dz;
      if (std::fabs(dz) < 1e-15) break;
    }
    x[i] = z;
    w[i] = 2.0 / ((1.0 - z * z) * d * d);
  }
}
}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) { std::printf("usage: test_laser_far <far.h5> \n"); return 2; }
  Units u;  // lambda0 = 0.8 um = wavelength of the file
  const LaserFileData D = readLaserFile(argv[1], "", -1, u);
  const double um = 1.0 / u.k0inv_um(), w = 8 * um, T = 20 * u.omega0_per_fs(), zR = 0.5 * D.omegaL * w * w;
  const double E0 = MC2_MEV * 1e6 / (u.k0inv_um() * 1e-6), amp = 1e12 / E0;  // the file: 1e12 V/m
  const double Rf = D.r0 + (D.nr - 1) * D.dr;
  const double tol = (D.dr / w) * (D.dr / w), tolFar = 1e-7;
  const int M = 1, K = 2, NK = 5, nr = 81, nt = 7;
  const double ck[NK] = {0.0, 0.75, 1.0, 0.25, 0.5};  // k = -2 .. 2
  std::vector<double> zeta(nt);
  for (int n = 0; n < nt; ++n) zeta[n] = (n - 3) * 0.4 * T + 0.3;
  std::vector<double> gx, gw, kap, wk;  // kappa grid: 100 panels of 16 points up to exp(-kappa^2 w^2 / 4) = e^-49
  gaussLegendre(16, gx, gw);
  const double kmax = 14.0 / w, h = kmax / 100;
  for (int p = 0; p < 100; ++p)
    for (int g = 0; g < 16; ++g) { kap.push_back(h * (p + 0.5 * (1 + gx[g]))); wk.push_back(0.5 * h * gw[g]); }
  const int nk = int(kap.size()), nw = 161;
  const double Wmax = 13.0 / T, dW = 2 * Wmax / (nw - 1);
  bool ok = true;
  long nFar = 0;
  struct Case { double ds, bg, rNeed; };
  const Case cases[] = {{-zR, 0, Rf}, {zR, 0, Rf}, {-zR, 0, 2 * Rf}, {-3 * zR, 0, 2 * Rf}, {zR, 1e-3, Rf}};
  std::printf("  file radius %.0f um, dr = %.2g um, w0 = 8 um; errors relative to the peak of the order nu, limits %.1e "
              "everywhere, %.0e in the background (|R_ref| < 1e-9 of the peak)\n", Rf / um, D.dr / um, tol, tolFar);
  for (const Case& c : cases) {
    LaserFileField::Params P;
    P.background = c.bg;
    const LaserFileField F(D, P, M, c.rNeed);
    std::vector<double> r(nr);
    for (int i = 0; i < nr; ++i) r[i] = c.rNeed * i / (nr - 1);
    std::vector<cd> o[2];
    for (int comp = 0; comp < 2; ++comp) F.field(c.ds, r, zeta, comp, o[comp], false);
    // reference envelopes a_k(r, tau), then R by the same map as the reader
    double peak[3] = {0, 0, 0}, err[3][4] = {};
    std::vector<double> E(size_t(nr) * nt * 3), V(E.size());  // |R - R_ref|, |R_ref|
#pragma omp parallel for schedule(dynamic)
    for (int i = 0; i < nr; ++i) {
      std::vector<double> J(size_t(3) * nk);
      for (int v = 0; v < 3; ++v)
        for (int p = 0; p < nk; ++p)
          J[size_t(v) * nk + p] = std::cyl_bessel_j(double(v), kap[p] * r[i]) * wk[p] * std::pow(kap[p] / w, v) * kap[p] *
                                  std::pow(0.5 * w * w, v + 1) * std::exp(-0.25 * kap[p] * kap[p] * w * w);
      std::vector<cd> sp(size_t(nt) * 3, cd(0.0));  // a_nu(r, tau) for c = 1
      for (int q = 0; q < nw; ++q) {
        const double W = -Wmax + q * dW, om = D.omegaL + W;
        const double S = std::sqrt(PI) * T * std::exp(-0.25 * W * W * T * T) * dW / (2 * PI);
        cd s[3] = {0.0, 0.0, 0.0};
        for (int p = 0; p < nk; ++p) {
          const cd e = std::polar(1.0, (std::sqrt(om * om - c.bg - kap[p] * kap[p]) - om) * c.ds);
          for (int v = 0; v < 3; ++v) s[v] += e * J[size_t(v) * nk + p];
        }
        for (int n = 0; n < nt; ++n)
          for (int v = 0; v < 3; ++v) sp[size_t(n) * 3 + v] += s[v] * S * std::polar(1.0, W * zeta[n]);  // tau = -zeta
      }
      for (int n = 0; n < nt; ++n) {
        cd a[NK], Rr[2], Rp[2];
        double ev[3] = {0, 0, 0}, pv[3] = {0, 0, 0};
        for (int k = -K; k <= K; ++k) a[k + K] = amp * ck[k + K] * sp[size_t(n) * 3 + std::abs(k)];
        envelopeToR(a, K, D.px, D.py, D.omegaL, -zeta[n], M, Rr, Rp);
        for (int m = 0; m <= M; ++m) {
          const cd R0 = o[0][(size_t(i) * nt + n) * 2 + m], R1 = o[1][(size_t(i) * nt + n) * 2 + m];
          if (m == 0) {  // orders 1
            ev[1] = std::max(std::abs(R0 - Rr[0]), std::abs(R1 - Rp[0]));
            pv[1] = std::max(std::abs(Rr[0]), std::abs(Rp[0]));
          } else {  // R_r - i R_phi = 2 conj(w_-1) has order 0, R_r + i R_phi = 2 w_1 order 2
            const cd s0 = Rr[1] - I_ * Rp[1], d0 = Rr[1] + I_ * Rp[1];
            ev[0] = std::abs(R0 - I_ * R1 - s0);
            pv[0] = std::abs(s0);
            ev[2] = std::abs(R0 + I_ * R1 - d0);
            pv[2] = std::abs(d0);
          }
        }
        const int b = std::min(3, int(4.0 * i / (nr - 1)));
#pragma omp critical
        for (int v = 0; v < 3; ++v) {
          peak[v] = std::max(peak[v], pv[v]);
          err[v][b] = std::max(err[v][b], ev[v]);
          E[(size_t(i) * nt + n) * 3 + v] = ev[v];
          V[(size_t(i) * nt + n) * 3 + v] = pv[v];
        }
      }
    }
    std::printf("  s - z_f = %+.0f z_R, omega_p^2 = %g, r_need = %.0f um:\n", c.ds / zR, c.bg, c.rNeed / um);
    for (int v = 0; v < 3; ++v) {
      double m = 0.0;
      std::printf("    nu = %d:", v);
      for (int b = 0; b < 4; ++b) {
        std::printf("  r < %.0f um: %.1e", c.rNeed * (b + 1) / 4 / um, err[v][b] / peak[v]);
        m = std::max(m, err[v][b] / peak[v]);
      }
      double bgr = 0.0;
      int nb = 0;
      for (size_t x = size_t(nt) * 3 + v; x < E.size(); x += 3)  // without the axis, where nu > 0 vanishes
        if (V[x] < 1e-9 * peak[v]) { bgr = std::max(bgr, E[x] / peak[v]); ++nb; }
      const bool good = m <= tol && bgr <= tolFar;
      if (nb) std::printf("  background: %.1e", bgr);
      nFar += nb;
      std::printf("  %s\n", good ? "ok" : "FAILED");
      ok = ok && good;
    }
  }
  if (!nFar) { std::printf("  no point far from the pulse was checked  FAILED\n"); ok = false; }
  return ok ? 0 : 1;
}
