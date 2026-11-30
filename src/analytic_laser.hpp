// ============================================================================
//  analytic_laser.hpp -- analytic laser pulses acting on the particles
//
//  Deck blocks 'analytic_laser': paraxial Gaussian pulses in any direction
//  (e.g. transverse to z), evaluated at the 3D position and lab time of a
//  particle. They act on the particles only (push and field ionization); the
//  field solver never sees them (no deposit, no evolution, no plasma response):
//  meant for short pulses that cross a dilute or empty region unchanged.
//
//  Lab time of a particle: t = z - zeta (code units, c = 1).
//
//  Pulse with wavenumber k (= omega), unit vectors k^ (direction), e^
//  (polarization), b^ = k^ x e^; local coordinates of d = r - r_focus:
//  l = d.k^, X = d.e^, Y = d.b^; retarded time tau = t - t0 - l. With
//  q = 1 + i l / zR, zR = k w0^2 / 2, u = exp(-(X^2 + Y^2) / (w0^2 q)) / q and
//  the field envelope g(tau) = exp(-tau^2 / T^2), the normalized vector potential is
//
//      a = Re[ -i a0 g(tau) u e^{-i (k tau - cep)} ] e^,
//
//  E = -d_t a along e^ (with the envelope derivative: int E dt = 0 at any point,
//  so an electron at rest before the pulse keeps no drift, and an electron born
//  at rest at t_b drifts with u = -a(t_b) after it, up to the gradient force),
//  B = E along b^ (plane-wave part), and the longitudinal parts of the paraxial
//  beam to first order in 1/(k w0) (div E = 0, B = curl a):
//
//      E_l = Re[(i / k) dX(log u) E_X],   B_l = -Re[dY(u) / u  a_c].
//
//  At the focus E = a0 k g cos(k (zeta - zeta_peak) + cep) for a pulse along +z,
//  the convention of the grid laser (block 'laser'). Paraxial: use w0 >~ wavelength.
// ============================================================================
#pragma once
#include <math.h>

#include "hd.hpp"
#include "particles.hpp"

namespace gem {

struct AnalyticPulseV {
  double k, a0, w0, zR;  // wavenumber, peak normalized vector potential, waist, Rayleigh length
  double f[3];           // focus
  double kh[3], e[3], b[3];  // direction, polarization, k^ x e^
  double t0;             // lab time of the envelope peak at the focus
  double T;              // 1/e half-duration of the field envelope
  double cep;
};

struct AnalyticV {
  int n = 0;
  const AnalyticPulseV* p = nullptr;
  double spp = 32.0;  // sub-steps per carrier period, in the frame of the particle
  GEM_HD bool any() const { return n > 0; }
};

// the envelope and the transverse profile count beyond these (amplitude < 2e-9 of the peak)
constexpr double ANALYTIC_CUT = 4.5;

// add the field of pulse P at (x, y, z, t) to F; also returns the vector potential in a[3] if a != nullptr
GEM_HD inline void analyticPulse(const AnalyticPulseV& P, double x, double y, double z, double t, EB& F,
                                 double* a = nullptr) {
  const double dx = x - P.f[0], dy = y - P.f[1], dz = z - P.f[2];
  const double l = dx * P.kh[0] + dy * P.kh[1] + dz * P.kh[2];
  const double tau = t - P.t0 - l;
  if (fabs(tau) > ANALYTIC_CUT * P.T) return;
  const double X = dx * P.e[0] + dy * P.e[1] + dz * P.e[2];
  const double Y = dx * P.b[0] + dy * P.b[1] + dz * P.b[2];
  const double lam = l / P.zR, d = 1.0 / (1.0 + lam * lam);
  const double qr = d, qi = -lam * d;  // 1/q
  const double s2 = (X * X + Y * Y) / (P.w0 * P.w0);
  const double er = -s2 * qr;
  if (er < -ANALYTIC_CUT * ANALYTIC_CUT) return;
  // u = exp(-s2 / q) / q
  const double ea = exp(er), ei = -s2 * qi;
  const double cr = ea * cos(ei), ci = ea * sin(ei);
  const double ur = cr * qr - ci * qi, ui = cr * qi + ci * qr;
  const double g = exp(-tau * tau / (P.T * P.T)), gp = -2.0 * tau / (P.T * P.T) * g;
  // phasor -i e^{-i psi}, psi = k tau - cep: (-sin psi, -cos psi)
  const double psi = P.k * tau - P.cep, sp = sin(psi), cp = cos(psi);
  const double hr = ur * (-sp) - ui * (-cp), hi = ur * (-cp) + ui * (-sp);  // u (-i e^{-i psi})
  const double ar = P.a0 * g * hr, ai = P.a0 * g * hi;                    // a_c
  // E_X = -d_tau a_c = a0 (i k g - g') h
  const double Er = P.a0 * (-gp * hr - P.k * g * hi), Ei = P.a0 * (-gp * hi + P.k * g * hr);
  // dX(log u) = -2 X / (w0^2 q), dY(log u) = -2 Y / (w0^2 q)
  const double cx = -2.0 * X / (P.w0 * P.w0), cy = -2.0 * Y / (P.w0 * P.w0);
  // E_l = Re[(i / k) cx (1/q) E_c]: (1/q) E_c = (pr, pi), i (pr + i pi) = -pi + i pr
  const double pr = qr * Er - qi * Ei, pi = qr * Ei + qi * Er;
  const double El = -cx * pi / P.k;
  // B_l = -Re[cy (1/q) a_c]
  const double Bl = -cy * (qr * ar - qi * ai);
  (void)pr;
  F.Ex += Er * P.e[0] + El * P.kh[0];
  F.Ey += Er * P.e[1] + El * P.kh[1];
  F.Ez += Er * P.e[2] + El * P.kh[2];
  F.Bx += Er * P.b[0] + Bl * P.kh[0];
  F.By += Er * P.b[1] + Bl * P.kh[1];
  F.Bz += Er * P.b[2] + Bl * P.kh[2];
  if (a) {
    a[0] += ar * P.e[0];
    a[1] += ar * P.e[1];
    a[2] += ar * P.e[2];
  }
}

GEM_HD inline void addAnalytic(const AnalyticV& A, double x, double y, double z, double t, EB& F) {
  for (int k = 0; k < A.n; ++k) analyticPulse(A.p[k], x, y, z, t, F);
}

// tag of an electron freed at (x, y, z, t): 1 + the index of the pulse with the largest |E| there (0: none). Stored in
// Particle::Zi of the freed electron (unused for electrons) and written with the beam list (HDF5 /particles/beam/pulse)
GEM_HD inline int analyticStrongest(const AnalyticV& A, double x, double y, double z, double t) {
  int best = 0;
  double e2 = 0.0;
  for (int k = 0; k < A.n; ++k) {
    EB F{};
    analyticPulse(A.p[k], x, y, z, t, F);
    const double v = F.Ex * F.Ex + F.Ey * F.Ey + F.Ez * F.Ez;
    if (v > e2) { e2 = v; best = k + 1; }
  }
  return best;
}

// 0 if no pulse can act on a particle at (x, y, z, t) with velocity v during the time dt; else the number of
// sub-steps that resolve the field along the path: spp per carrier period of the Doppler-shifted phase
// k (1 - v.k^), plus the envelope (1/T) and the crossing of the spot (|v| / w0)
GEM_HD inline int analyticSubsteps(const AnalyticV& A, double x, double y, double z, double t, double dt,
                                   double vx, double vy, double vz) {
  double rate = 0.0;
  bool nearAny = false;
  const double v = sqrt(vx * vx + vy * vy + vz * vz);
  for (int k = 0; k < A.n; ++k) {
    const AnalyticPulseV& P = A.p[k];
    const double dx = x - P.f[0], dy = y - P.f[1], dz = z - P.f[2];
    const double l = dx * P.kh[0] + dy * P.kh[1] + dz * P.kh[2];
    const double tau = t - P.t0 - l;
    // tau changes by (1 - v.k^) dt <= 2 dt, the position by v dt <= dt
    if (tau > ANALYTIC_CUT * P.T || tau + 2.0 * dt < -ANALYTIC_CUT * P.T) continue;
    const double X = dx * P.e[0] + dy * P.e[1] + dz * P.e[2];
    const double Y = dx * P.b[0] + dy * P.b[1] + dz * P.b[2];
    const double la = (fabs(l) + dt) / P.zR;
    const double w = P.w0 * sqrt(1.0 + la * la);
    if (sqrt(X * X + Y * Y) > ANALYTIC_CUT * w + dt) continue;
    nearAny = true;
    const double vk = vx * P.kh[0] + vy * P.kh[1] + vz * P.kh[2];
    rate = fmax(rate, P.k * (1.0 - vk) + 1.0 / P.T + v / P.w0);
  }
  if (!nearAny) return 0;
  const double ns = ceil(dt * rate * A.spp / (2.0 * 3.14159265358979323846));
  return ns < 1.0 ? 1 : (ns > 1048576.0 ? 1048576 : int(ns));
}

// Streaming push through the zeta-length hl with nsub sub-steps (Simulation::pushStreamParticle; each sub-step
// the same predictor-corrector for the time of |dzeta| = hl/nsub), grid field f (constant over the path) plus
// the analytic pulses at the midpoint of each sub-step. Returns the momentum after the path, the mean velocity
// (displacement / time), the time and, if the particle reaches sTrap with gamma >= trapGamma, trapped = 1 and its
// zeta then. The caller moves the particle: x += vx dt, ...
struct StreamResult {
  double ux, uy, uz, vx, vy, vz, dt, zeta;
  int trapped;
};
GEM_HD inline void analyticStreamPush(const AnalyticV& A, const Particle& p, const EB& f, double hl, int nsub,
                                      double sTrap, double trapGamma, StreamResult& o) {
  double x = p.x, y = p.y, z = p.z, zeta = p.zeta, ux = p.ux, uy = p.uy, uz = p.uz, T = 0.0;
  const double hs = hl / nsub;
  o.trapped = 0;
  for (int j = 0; j < nsub; ++j) {
    const double g0 = sqrt(1.0 + ux * ux + uy * uy + uz * uz), omv0 = (g0 - uz) / g0;
    const double dt0 = hs / omv0;
    const double zm = z + 0.5 * dt0 * uz / g0;
    EB F = f;
    addAnalytic(A, x + 0.5 * dt0 * ux / g0, y + 0.5 * dt0 * uy / g0, zm, zm - (zeta - 0.5 * hs), F);
    double ax = ux, ay = uy, az = uz;
    boris(ax, ay, az, F, p.qm, dt0);
    double g1 = sqrt(1.0 + ax * ax + ay * ay + az * az);
    double dt = 2.0 * hs / (omv0 + (g1 - az) / g1);
    ax = ux; ay = uy; az = uz;
    boris(ax, ay, az, F, p.qm, dt);
    g1 = sqrt(1.0 + ax * ax + ay * ay + az * az);
    double vx = 0.5 * (ux / g0 + ax / g1), vy = 0.5 * (uy / g0 + ay / g1), vz = 0.5 * (uz / g0 + az / g1);
    if (z + vz * dt >= sTrap && g1 >= trapGamma) {
      const double dtp = fmax(0.0, (sTrap - z) / fmax(vz, 1e-3));
      ax = ux; ay = uy; az = uz;
      boris(ax, ay, az, F, p.qm, dtp);
      g1 = sqrt(1.0 + ax * ax + ay * ay + az * az);
      vx = 0.5 * (ux / g0 + ax / g1); vy = 0.5 * (uy / g0 + ay / g1); vz = 0.5 * (uz / g0 + az / g1);
      x += vx * dtp; y += vy * dtp; z += vz * dtp;
      zeta -= (1.0 - vz) * dtp;
      ux = ax; uy = ay; uz = az;
      T += dtp;
      o.trapped = 1;
      break;
    }
    x += vx * dt; y += vy * dt; z += vz * dt;
    zeta -= hs;
    ux = ax; uy = ay; uz = az;
    T += dt;
  }
  o.ux = ux; o.uy = uy; o.uz = uz;
  o.dt = T;
  o.zeta = zeta;
  if (T > 0.0) {
    o.vx = (x - p.x) / T; o.vy = (y - p.y) / T; o.vz = (z - p.z) / T;
  } else {
    o.vx = o.vy = o.vz = 0.0;
  }
}

// Beam push over dz (one sub-step of the beam list) in the grid + external field f and the analytic pulses:
// returns false (nothing done) if no pulse acts during the sub-step; else pushes in m sub-steps of dz/m and
// returns true. Each sub-step is centred, as the streaming push with z and zeta exchanged: the time dt of the
// advance h in z from the mean of v_z before and after (predictor-corrector), the pulse at the middle of the
// sub-step, the position with the mean velocity (z advances by exactly h, the time by dt: zeta += h - dt).
// (The ordinary beam push takes dt = dz / v_z before the kick; in a pulse that makes v_z oscillate this is only
// first order: 1.4e-2 a0 error in the kick of a slow electron at 30 sub-steps per period, tests/test_analytic.)
GEM_HD inline bool analyticBeamStep(const AnalyticV& A, Particle& p, const EB& f, double dz, int useVay) {
  double gm = gammaOf(p);
  const double vz0 = fmax(p.uz / gm, 1e-6);
  const int m = analyticSubsteps(A, p.x, p.y, p.z, p.z - p.zeta, dz / vz0, p.ux / gm, p.uy / gm, p.uz / gm);
  if (m == 0) return false;
  const double h = dz / m;
  for (int j = 0; j < m; ++j) {
    const double g0 = gammaOf(p), w0 = fmax(p.uz / g0, 1e-6);
    const double dt0 = h / w0;
    EB F = f;
    addAnalytic(A, p.x + 0.5 * dt0 * p.ux / g0, p.y + 0.5 * dt0 * p.uy / g0, p.z + 0.5 * h,
                p.z - p.zeta + 0.5 * dt0, F);
    double ux = p.ux, uy = p.uy, uz = p.uz;
    if (useVay) vay(ux, uy, uz, F, p.qm, dt0);
    else boris(ux, uy, uz, F, p.qm, dt0);
    double g1 = sqrt(1.0 + ux * ux + uy * uy + uz * uz);
    const double dt = 2.0 * h / (w0 + fmax(uz / g1, 1e-6));
    ux = p.ux; uy = p.uy; uz = p.uz;
    if (useVay) vay(ux, uy, uz, F, p.qm, dt);
    else boris(ux, uy, uz, F, p.qm, dt);
    g1 = sqrt(1.0 + ux * ux + uy * uy + uz * uz);
    p.x += 0.5 * (p.ux / g0 + ux / g1) * dt;
    p.y += 0.5 * (p.uy / g0 + uy / g1) * dt;
    p.ux = ux; p.uy = uy; p.uz = uz;
    p.zeta += h - dt;
    p.z += h;
  }
  return true;
}

}  // namespace gem
