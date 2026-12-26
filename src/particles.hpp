// ============================================================================
//  particles.hpp -- macroparticle record and relativistic Boris pusher
// ============================================================================
#pragma once
#include <math.h>

#include "hd.hpp"

namespace gem {

// species id:
//   >= 0                             index of the bunch in the deck
//   SPECIES_TRAPPED            (-1)  plasma electrons trapped and moved to the beam list
//   SPECIES_PLASMA             (-2)  streaming plasma electrons
//   SPECIES_TRAPPED_ION        (-3)  ions that reached the next s-level (not expected)
//   SPECIES_ION_BASE - s       (-10 ... -19)  streaming ions of ion block s
//   SPECIES_IONIZED_BASE - s   (-20 ... -29)  electrons freed by ionization of ion block s
//   SPECIES_TRAPPED_IONIZED_BASE - s  (-30 ... -39)  such electrons after trapping
// particle status: 0 alive, 1 trapped (reached the next s-level in this slice),
// 2 lost, 3 beam particle returning to streaming, STATUS_WAITING streaming
// particle that joins the march when it reaches its zeta
constexpr int STATUS_WAITING = 4;

constexpr int SPECIES_TRAPPED = -1;
constexpr int SPECIES_PLASMA = -2;
constexpr int SPECIES_TRAPPED_ION = -3;
constexpr int SPECIES_ION_BASE = -10;
constexpr int SPECIES_IONIZED_BASE = -20;
constexpr int SPECIES_TRAPPED_IONIZED_BASE = -30;
GEM_HD inline bool isIon(int sp) { return (sp <= SPECIES_ION_BASE && sp > SPECIES_IONIZED_BASE) || sp == SPECIES_TRAPPED_ION; }
GEM_HD inline bool isIonizationElectron(int sp) { return sp <= SPECIES_IONIZED_BASE && sp > SPECIES_TRAPPED_IONIZED_BASE; }
// electrons that came from the stream (not a bunch of the deck, not an ion)
GEM_HD inline bool isTrappedElectron(int sp) { return sp == SPECIES_TRAPPED || sp <= SPECIES_TRAPPED_IONIZED_BASE; }
GEM_HD inline int ionIndex(int sp) { return SPECIES_ION_BASE - sp; }            // for streaming ions
GEM_HD inline int ionizedIndex(int sp) { return SPECIES_IONIZED_BASE - sp; }    // for ionization electrons

struct Particle {
  double x, y, z;     // Cartesian transverse position, z = lab coordinate (= s for GT2)
  double ux, uy, uz;  // gamma v
  double q;           // macroparticle charge [code units], signed
  double qm;          // charge-to-mass ratio in units of e/m_e (-1 electron, +1 positron)
  double zeta;        // fast coordinate
  int status;         // see above
  int sp;             // species id (see above)
  double w;           // ions: number of atoms (in units of the code charge), q = Zi * w
  int Zi;             // ions: charge state
  int sub;            // MPI pipeline: next sub-step of a beam push continued on the next rank
  unsigned long long id;  // parallel engine: key of the random numbers (ionization)
};

struct EB {
  double Ex, Ey, Ez, Bx, By, Bz;
};

// relativistic Boris push, charge-to-mass ratio qm, time step dt
GEM_HD inline void boris(double& ux, double& uy, double& uz, const EB& f, double qm, double dt) {
  const double qh = 0.5 * qm * dt;
  double umx = ux + qh * f.Ex, umy = uy + qh * f.Ey, umz = uz + qh * f.Ez;
  double gm = sqrt(1.0 + umx * umx + umy * umy + umz * umz);
  double tx = qh * f.Bx / gm, ty = qh * f.By / gm, tz = qh * f.Bz / gm;
  double t2 = tx * tx + ty * ty + tz * tz;
  double upx = umx + (umy * tz - umz * ty);
  double upy = umy + (umz * tx - umx * tz);
  double upz = umz + (umx * ty - umy * tx);
  double s = 2.0 / (1.0 + t2);
  double vx = umx + s * (upy * tz - upz * ty);
  double vy = umy + s * (upz * tx - upx * tz);
  double vz = umz + s * (upx * ty - upy * tx);
  ux = vx + qh * f.Ex; uy = vy + qh * f.Ey; uz = vz + qh * f.Ez;
}

// relativistic Vay push (J.-L. Vay, Phys. Plasmas 15, 056701 (2008)): for
// E + v x B = 0 the momentum does not change, for any dt. The Boris push does
// not keep this cancellation: for a beam in its own field (net force ~ E/gamma^2)
// it adds a spurious force ~ (q E dt)^2 that can exceed the physical one by
// orders of magnitude at gamma ~ 1000 and large steps.
GEM_HD inline void vay(double& ux, double& uy, double& uz, const EB& f, double qm, double dt) {
  const double e = 0.5 * qm * dt;
  const double ig = 1.0 / sqrt(1.0 + ux * ux + uy * uy + uz * uz);
  const double vx = ux * ig, vy = uy * ig, vz = uz * ig;
  // u' = u + q dt/m (E + v x B / 2)
  const double upx = ux + e * (2.0 * f.Ex + vy * f.Bz - vz * f.By);
  const double upy = uy + e * (2.0 * f.Ey + vz * f.Bx - vx * f.Bz);
  const double upz = uz + e * (2.0 * f.Ez + vx * f.By - vy * f.Bx);
  const double tx = e * f.Bx, ty = e * f.By, tz = e * f.Bz;
  const double tau2 = tx * tx + ty * ty + tz * tz;
  const double ust = upx * tx + upy * ty + upz * tz;
  const double sigma = 1.0 + upx * upx + upy * upy + upz * upz - tau2;
  const double gnew = sqrt(0.5 * (sigma + sqrt(sigma * sigma + 4.0 * (tau2 + ust * ust))));
  const double ax = tx / gnew, ay = ty / gnew, az = tz / gnew;
  const double s = 1.0 / (1.0 + ax * ax + ay * ay + az * az);
  const double ut = upx * ax + upy * ay + upz * az;
  ux = s * (upx + ut * ax + upy * az - upz * ay);
  uy = s * (upy + ut * ay + upz * ax - upx * az);
  uz = s * (upz + ut * az + upx * ay - upy * ax);
}

GEM_HD inline double gammaOf(const Particle& p) { return sqrt(1.0 + p.ux * p.ux + p.uy * p.uy + p.uz * p.uz); }

// ---------------------------------------------------------------- ionization electrons near trapping
// A streaming macroparticle stands for the plasma of one level step Delta, and the slice march assumes that every
// level brings the same particles again (the quasi-static stream: the density piles up as 1/(1 - v_z)). For an
// electron that has advanced D = z - s^0 in z since the level start, the copies that would sit at the plane come
// from the source at z - D; for a source that changes on the scale of D (an ionizing spot, a thin dopant layer) the
// pile-up then overcounts the charge. numerics.ionized_source_weight multiplies the stream deposit of an ionization
// electron born in this level by n_s(zmid - D) / n_s(zmid) (n_s: atom density of its ion block at the level centre
// zmid = s^0 + Delta/2, tabulated at D = k Delta, k < SOURCE_K, linear in between, the last value beyond).
constexpr int SOURCE_K = 8;
constexpr int SOURCE_MAX_IONS = 10;  // ion blocks (species -20 ... -29)
struct SourceV {
  int on = 0;                       // numerics.ionized_source_weight
  unsigned long long key = 0;       // id >> 32 of the particles loaded in this level (step + 1)
  double s0 = 0.0, delta = 1.0;     // level start, step Delta
  double w[SOURCE_MAX_IONS][SOURCE_K] = {};
};
GEM_HD inline double sourceWeight(const SourceV& S, int sp, unsigned long long id, double zmidPath) {
  if (!S.on || !isIonizationElectron(sp) || (id >> 32) != S.key) return 1.0;
  const int s = ionizedIndex(sp);
  if (s >= SOURCE_MAX_IONS) return 1.0;
  const double u = (zmidPath - S.s0) / S.delta;
  if (!(u > 0.0)) return S.w[s][0];
  const int k = int(u);
  if (k >= SOURCE_K - 1) return S.w[s][SOURCE_K - 1];
  const double a = u - k;
  return (1.0 - a) * S.w[s][k] + a * S.w[s][k + 1];
}
// ---------------------------------------------------------------- splitting of heavy trapped particles
// numerics.trap_max_charge: a trapped macroparticle with |q| > qmax joins the beam list as n = ceil(|q|/qmax) pieces
// (at most nmax; qmax <= 0: no split). Piece k of n has q/n (and w/n), the same momentum, and the radius
// r_k = r + ((k + 1/2)/n - 1/2) h along its radial direction, h = min(width of its radial cell, 2 r): the pieces fill
// the cell the macroparticle stands for. Sum of charge, momentum and current (same velocity) and the centre of charge
// (x, y, r, zeta) are those of the original; zeta is not changed (no piece lands in a slice already solved).
GEM_HD inline int trapPieces(double q, double qmax, int nmax) {
  if (!(qmax > 0.0)) return 1;
  const double a = fabs(q) / qmax;
  if (!(a > 1.0)) return 1;
  const double n = ceil(a);
  return n >= double(nmax) ? nmax : int(n);
}
GEM_HD inline Particle trapPiece(const Particle& t, int k, int n, double cellWidth) {
  Particle p = t;
  if (n <= 1) return p;
  p.q = t.q / n;
  p.w = t.w / n;
  const double r = sqrt(t.x * t.x + t.y * t.y);
  if (r > 0.0) {
    const double h = cellWidth < 2.0 * r ? cellWidth : 2.0 * r;
    const double f = (r + ((k + 0.5) / n - 0.5) * h) / r;
    p.x = t.x * f;
    p.y = t.y * f;
  }
  return p;
}

// gamma a streaming particle needs to leave the level (numerics.trap_gamma / trap_gamma_ion)
GEM_HD inline double trapGammaOf(int sp, double trapGamma, double trapGammaIon) {
  return isIonizationElectron(sp) ? trapGammaIon : trapGamma;
}

}  // namespace gem
