// ============================================================================
//  engine.cpp -- kernels of the parallel engine (see engine.hpp)
//
//  Every function below that is marked GEM_HD is a line-by-line port of the
//  corresponding member of Simulation / FieldSolver (simulation.cpp,
//  solver.cpp). Differences to the serial code:
//    * deposition with atomic additions (order of the sums not fixed);
//    * random numbers of the field ionization from a counter-based generator,
//      keyed by (seed, particle id, step, slice, pass, draw): statistically
//      equivalent to the serial code, independent of the thread schedule;
//    * particles that join the march later (re-streaming) wait in the
//      streaming list with status WAITING until the march reaches their zeta;
//    * trapped / lost streaming particles are marked, not erased (the
//      streaming list is rebuilt every step anyway).
// ============================================================================
#include "engine.hpp"
#include "bloch.hpp"

#include <algorithm>
#include <array>
#include <complex>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include "portable.hpp"
#include "radiation.hpp"
#include "rng.hpp"
#include "simulation.hpp"

namespace gem {
namespace dev {

using par::Team;

constexpr int WAITING = STATUS_WAITING;

// counters in device memory
enum { C_STREAM, C_BORN, C_BEAM, C_TMP, C_PNEXT, C_PPREV, C_OVERFLOW, C_TRAP, C_COUNT };  // C_TRAP: MPI block
enum { L_RESTREAM, L_TRAPPED, L_RESTREAM_TRAPPED, L_COUNT };

// ---------------------------------------------------------------- views
struct W {
  int a;
  double wa, wb;
  int mode;  // 0: between a and a+1;  1: inside r < c_0 (centres);  2: outside
};

struct GridV {
  int N;
  const double *rho, *c, *Af, *Ac, *Vf, *Vc, *kC, *kF;
  // number of entries of x[0..n) that are <= r (std::upper_bound)
  GEM_HD static int upper(const double* x, int n, double r) {
    int lo = 0, hi = n;
    while (lo < hi) {
      const int mid = (lo + hi) >> 1;
      if (x[mid] > r) hi = mid; else lo = mid + 1;
    }
    return lo;
  }
  GEM_HD W locC(double r) const {
    if (r < c[0]) return {0, 1.0, 0.0, 1};
    if (r >= c[N - 1]) return {N - 1, 1.0, 0.0, 2};
    const int a = upper(c, N, r) - 1;
    const double x = (r * r - c[a] * c[a]) / (c[a + 1] * c[a + 1] - c[a] * c[a]);
    const double wb = x + kC[a] * x * (1.0 - x);
    return {a, 1.0 - wb, wb, 0};
  }
  GEM_HD W locF(double r) const {
    if (r >= rho[N]) return {N, 1.0, 0.0, 2};
    const int a = upper(rho, N + 1, r) - 1;
    const double x = (r * r - rho[a] * rho[a]) / (rho[a + 1] * rho[a + 1] - rho[a] * rho[a]);
    const double wb = x + kF[a] * x * (1.0 - x);
    return {a, 1.0 - wb, wb, 0};
  }
  GEM_HD W locC_lin(double r) const {
    if (r < c[0]) return {0, 1.0, 0.0, 1};
    if (r >= c[N - 1]) return {N - 1, 1.0, 0.0, 2};
    const int a = upper(c, N, r) - 1;
    const double wb = (r - c[a]) / (c[a + 1] - c[a]);
    return {a, 1.0 - wb, wb, 0};
  }
  GEM_HD W locF_lin(double r) const {
    if (r >= rho[N]) return {N, 1.0, 0.0, 2};
    const int a = upper(rho, N + 1, r) - 1;
    const double wb = (r - rho[a]) / (rho[a + 1] - rho[a]);
    return {a, 1.0 - wb, wb, 0};
  }
};

// The views take the GLOBAL slice / half-cell index, like Fields / Currents on the host (fields.hpp): the
// device arrays hold the stored slices [n0, n0 + ns) and half-cells [k0, k0 + nk) in the host layout
// (the whole window: n0 = 0, ns = Nz + 1; k0 = 0, nk = Nz).
struct FieldsV {
  int M, Nz, N;
  cplx *Rr, *Lr, *Bz, *Rp, *Lp, *Ez;
  int n0, ns;
  GEM_HD size_t f(int m, int n, int i) const { return (size_t(m) * ns + (n - n0)) * (N + 1) + i; }
  GEM_HD size_t c(int m, int n, int i) const { return (size_t(m) * ns + (n - n0)) * N + i; }
};

struct CurrV {
  int M, Nz, N;
  cplx *jr, *jp, *jz;
  double *rho, *rhoi;
  int k0, nk;
  GEM_HD bool has(int k) const { return k >= k0 && k < k0 + nk; }
  GEM_HD size_t f(int m, int k, int i) const { return (size_t(m) * nk + (k - k0)) * (N + 1) + i; }
  GEM_HD size_t c(int m, int k, int i) const { return (size_t(m) * nk + (k - k0)) * N + i; }
  GEM_HD size_t d(int k, int i) const { return size_t(k - k0) * N + i; }  // rho, rhoi
};

struct LevelV {
  double logpre, power, expo, Epeak, Emin;
};
struct AdkV {
  int Z0, Zmax;
  double Emin_all;
  const LevelV* lev;  // index k (charge state before the ionization)
};
struct IonV {
  int mobile, ionization, Zmax;
  double mass;
};
struct TriV {
  int i0, n;
  const double *a, *cp, *den;
  // partition method (P > 0; Laszlo, Giles & Appleyard, ACM TOMS 42, 31 (2016), as in QUARZ): P chunks
  // [s_k, e_k) of the rows; everything that depends on the matrix only is precomputed on the host:
  //   r, fc: forward elimination inside a chunk (reciprocal pivot, forward super-diagonal), per row
  //   qa, qc: final coefficients, x_i = qd_i - qa_i x_s - qc_i x_{e-1} for s < i < e-1, per row
  //   cs: super-diagonal of the first row of every chunk
  //   al, ga: PCR coefficients of the reduced system of 2P rows, per level; fbi: 1 / final diagonal
  int P, L;
  const double *r, *fc, *qa, *qc, *cs, *al, *ga, *fbi;
};
// the same partition data for a tridiagonal matrix with complex coefficients (always P > 0; a: sub-diagonal)
struct TriVC {
  int i0, n, P, L;
  const cplx *a, *r, *fc, *qa, *qc, *cs, *al, *ga, *fbi;
};
// pentadiagonal systems (dielectric slice matrices, the vector source filter) as block-tridiagonal ones with 2x2
// complex blocks: unknowns (x_2I, x_2I+1) form block I (padded with an identity row to an even count). M2: a block
// (row-major), V2: a pair of unknowns (two consecutive entries of a cplx array). BlkV: partition data of the blocks.
struct M2 {
  cplx a, b, c, d;
};
struct V2 {
  cplx x, y;
};
GEM_HD inline V2 operator+(const V2& p, const V2& q) { return V2{p.x + q.x, p.y + q.y}; }
GEM_HD inline V2 operator-(const V2& p, const V2& q) { return V2{p.x - q.x, p.y - q.y}; }
// coefficient times unknown: real, complex or 2x2 block
GEM_HD inline cplx mulc(double s, const cplx& v) { return s * v; }
GEM_HD inline cplx mulc(const cplx& s, const cplx& v) { return s * v; }
GEM_HD inline V2 mulc(const M2& m, const V2& v) { return V2{m.a * v.x + m.b * v.y, m.c * v.x + m.d * v.y}; }
struct BlkV {
  int i0, n, P, L;
  const M2 *a, *r, *fc, *qa, *qc, *cs, *al, *ga, *fbi;
};

// numerics.theta_stiff (FieldSolver::thetaStiff), per matrix class and mode T: a = c h Delta, the LU factors of the
// pentadiagonal implicit matrices (5 N per T, Banded5 layout) and the Thomas factors of S = 1 - a Lap (N per T);
// per mode the radial Laplacians (sub, diagonal, super; N per mode). Centres: rows 0..N-1; faces: rows i0..N-1.
// part = 1 (partition method, numerics.tridiag): the solves run on all threads of the team, with S as TriV
// (sT[2 T + k], k = 0 centres, 1 faces) and the pentadiagonal matrix as the product of two tridiagonal ones,
// 16 - al1 Lap + al2 Lap^2 = al2 (Lap - lambda_+) (Lap - lambda_-), complex shifts in general
// (fT[4 T + 2 k + j]: j = 0 the factor al2 (Lap - lambda_+), j = 1 Lap - lambda_-)
struct StiffV {
  int on;
  const double* a;
  const cplx *bc, *bf;
  const double *sca, *sccp, *scden, *sfa, *sfcp, *sfden;
  const double *lca, *lcb, *lcc, *lfa, *lfb, *lfc;
  int part;
  const TriV* sT;
  const TriVC* fT;
};

// dielectric (FieldSolver::setDielectric): chi of the levels s^1 and s^0 on the centres and faces, the LU factors of
// the pentadiagonal slice matrices (5 (2N+1) per class and mode, Banded5 layout, (b_0, e_0, b_1, ...) interleaved),
// and the running polarization currents J^0, J^1 of the transverse components by slice parity n & 1:
// r components [2][(M+1)(N+1)], phi components [2][(M+1) N]
struct DielV {
  int on;
  const double *chiC1, *chiF1, *chiC0, *chiF0;
  const cplx* band;
  cplx *J0r, *J0p, *J1r, *J1p;
  int part;         // 1: the slice matrices by the block partition method (numerics.tridiag = partition)
  const BlkV* bb;   // per class and mode
};

// bound electrons (BoundMedium, bound.hpp): the medium of the march on the device. Nodes j = i n_phi + k (centres
// i < nc, angles k); the running states of both levels at slice n+1 (st0, st1, Ex0, Ex1, Jr0, Jr1: uploaded from the
// host before the march, downloaded after it), node currents Jx, Hx, mode currents J0, J1 (slice), H (half-cell),
// the saved J1, H of the last pass (commit correction), jrc (scratch); the ADK tables of the levels
struct BoundV {
  int on, nphi, nc, ion, sp;  // sp: linked ion species
  BlochLines L;
  const double *cs, *sn, *na0, *na1;
  BlochNode *st0, *st1;
  double *Ex0, *Ex1, *Jr0, *Jr1, *Jx, *Hx;
  cplx *J0r, *J0p, *J1r, *J1p, *Hr, *Hp, *jrc, *sJ1r, *sJ1p, *sHr, *sHp;
  AdkV adk[3];
};

struct Params {
  int M, Nz, N;
  double Delta;  // step of the current s^0 -> s^1
  double theta;      // implicitness of the R update (numerics.theta)
  StiffV stiff;      // numerics.theta_stiff
  int consistent;    // numerics.beam_consistent
  double trapExtra;  // (trap_advance - 1) * Delta: advance in z beyond s^1 before a particle leaves the level
  double trapGamma;  // and only if its gamma is at least this (numerics.trap_gamma; 0: any)
  double trapGammaIon;  // the same for ionization electrons (numerics.trap_gamma_ion)
  double trapQmax;      // heavier trapped particles join the beam list as pieces (Simulation::trapMaxCharge; 0: off)
  int trapNmax;         // at most this many pieces (numerics.trap_split_max)
  SourceV src;        // numerics.ionized_source_weight: table of this level (Simulation::sourceTable)
  ZetaView zv;   // longitudinal grid
  const int* cls;  // matrix class of slice n (FieldSolver::classOf)
  ExternalV ext;   // external fields (undulators)
  AnalyticV an;    // analytic laser pulses
  int vay;         // beam list: Vay pusher (else Boris)
  RadParams rad;   // radiation reaction of the beam list
  double beamDzMax;  // numerics.beam_dz_max (sub-steps of the beam push)
  GridV g;
  // metal wall (FieldSolver::setWall): last face inside, ghost centre, control volume of face K, wall present,
  // slope of the step, w a of centre row K-1 per class and mode; particles are lost at r >= rWall (r_max without a wall)
  int wK, wNeu;
  double wR, wAf, wSlope, rWall;
  const double* wA;
  int nIons;
  const IonV* ions;
  const AdkV* adk;
  double vz_min, vz_beam;
  unsigned long long seed;
  DielV diel;
  BoundV bound;
};

// ---------------------------------------------------------------- ADK rate
GEM_HD inline double adkRaw(const LevelV& L, double E) {
  if (!(E > 0)) return 0.0;
  E = fmin(E, L.Epeak);
  return exp(L.logpre - L.power * log(E) + L.expo / E);
}
GEM_HD inline double adkRate(const AdkV& R, int k, double E) {
  if (k < R.Z0 || k >= R.Zmax) return 0.0;
  const LevelV& L = R.lev[k];
  if (E < L.Emin) return 0.0;
  return adkRaw(L, E);
}

// ---------------------------------------------------------------- bound electrons (BoundMedium)
// E_x at node (i, k) of slice n (BoundMedium::fieldAt)
GEM_HD inline double boundField(const BoundV& B, const GridV& g, const FieldsV& F, int M, int n, int i, int k) {
  const double w = (g.c[i] - g.rho[i]) / (g.rho[i + 1] - g.rho[i]);
  const cplx e(B.cs[k], B.sn[k]);
  double Er = 0.0, Ep = 0.0;
  cplx em = e;
  for (int m = 0; m <= M; ++m) {
    const size_t f = F.f(m, n, 0), c = F.c(m, n, 0);
    const cplx ep = 0.5 * (F.Rp[c + i] + F.Lp[c + i]);
    const cplx e0 = (i > 0) ? 0.5 * (F.Rr[f + i] + F.Lr[f + i]) : (m == 1 ? cplx(0.0, -1.0) * ep : cplx());
    const cplx e1 = 0.5 * (F.Rr[f + i + 1] + F.Lr[f + i + 1]);
    const cplx er = (1.0 - w) * e0 + w * e1;
    if (m == 0) { Er = er.re; Ep = ep.re; continue; }
    Er += 2.0 * (er * em).re;
    Ep += 2.0 * (ep * em).re;
    em = em * e;
  }
  return Er * B.cs[k] - Ep * B.sn[k];
}
// ionization rates of the levels, mean of the half-cell ends (BoundMedium::rates)
GEM_HD inline void boundRates(const BoundV& B, double E0, double E1, double& g0, double& g1, double& g2) {
  const double a0 = fabs(E0), a1 = fabs(E1);
  g0 = 0.5 * (adkRate(B.adk[0], 0, a0) + adkRate(B.adk[0], 0, a1));
  g1 = 0.5 * (adkRate(B.adk[1], 0, a0) + adkRate(B.adk[1], 0, a1));
  g2 = B.L.n > 1 ? 0.5 * (adkRate(B.adk[2], 0, a0) + adkRate(B.adk[2], 0, a1)) : 0.0;
}
// normalized populations at the node nearest to (x, y) (BoundMedium::populations)
GEM_HD inline void boundPopulations(const BoundV& B, const GridV& g, double x, double y, double& p0, double& p1,
                                    double& p2) {
  p0 = 1.0; p1 = 0.0; p2 = 0.0;
  const double r = sqrt(x * x + y * y);
  const int i = GridV::upper(g.rho, g.N + 1, r) - 1;
  if (i < 0 || i >= B.nc || B.na1[i] == 0.0) return;
  double ph = atan2(y, x);
  if (ph < 0) ph += 2.0 * PI;
  const int k = int(llround(ph / (2.0 * PI) * B.nphi)) % B.nphi;
  const BlochNode& q = B.st1[size_t(i) * B.nphi + k];
  const double t = q.p0 + q.p1 + q.p2;
  if (!(t > 0)) return;
  p0 = q.p0 / t; p1 = q.p1 / t; p2 = q.p2 / t;
}

// ---------------------------------------------------------------- gather
// (Simulation::accumulate)
GEM_HD inline void accumulate(const GridV& g, const FieldsV& F, int m, int n, double w, double r, const W& wc,
                              const W& wf, cplx& er, cplx& ep, cplx& ez, cplx& br, cplx& bp, cplx& bz) {
  const int N = g.N;
  const size_t cb = F.c(m, n, 0), fb = F.f(m, n, 0);
  auto EpC = [&](int i) { return 0.5 * (F.Rp[cb + i] + F.Lp[cb + i]); };
  auto BrC = [&](int i) { return 0.5 * (F.Lp[cb + i] - F.Rp[cb + i]); };
  auto EzC = [&](int i) { return F.Ez[cb + i]; };
  const double c0 = g.c[0], c1 = g.c[1];
  auto axis = [&](cplx f0, cplx f1) { return (c1 * f0 - c0 * f1) / (c1 - c0); };
  cplx ep0, br0;
  if (m == 1) { ep0 = axis(EpC(0), EpC(1)); br0 = axis(BrC(0), BrC(1)); }

  cplx vep, vbr, vez;
  if (wc.mode == 0) {
    vep = wc.wa * EpC(wc.a) + wc.wb * EpC(wc.a + 1);
    vbr = wc.wa * BrC(wc.a) + wc.wb * BrC(wc.a + 1);
    vez = wc.wa * EzC(wc.a) + wc.wb * EzC(wc.a + 1);
  } else if (wc.mode == 2) {
    vep = EpC(N - 1); vbr = BrC(N - 1); vez = EzC(N - 1);
  } else {
    const double x = r / c0;
    vez = EzC(0) * ((m == 0) ? 1.0 : pow(x, double(m)));
    if (m == 0) { vep = EpC(0) * x; vbr = BrC(0) * x; }
    else if (m == 1) { vep = ep0 + (EpC(0) - ep0) * x; vbr = br0 + (BrC(0) - br0) * x; }
    else { const double fx = pow(x, double(m - 1)); vep = EpC(0) * fx; vbr = BrC(0) * fx; }
  }
  // faces (face 0 for m = 1 from regularity): E_r(0) = -i ep0, B_phi(0) = i br0
  auto ErF = [&](int i) -> cplx {
    if (i == 0) return (m == 1) ? cplx(ep0.im, -ep0.re) : cplx();
    return 0.5 * (F.Rr[fb + i] + F.Lr[fb + i]);
  };
  auto BpF = [&](int i) -> cplx {
    if (i == 0) return (m == 1) ? cplx(-br0.im, br0.re) : cplx();
    return 0.5 * (F.Rr[fb + i] - F.Lr[fb + i]);
  };
  auto BzF = [&](int i) { return F.Bz[fb + i]; };
  cplx ver, vbp, vbz;
  if (wf.mode == 0) {
    ver = wf.wa * ErF(wf.a) + wf.wb * ErF(wf.a + 1);
    vbp = wf.wa * BpF(wf.a) + wf.wb * BpF(wf.a + 1);
    vbz = wf.wa * BzF(wf.a) + wf.wb * BzF(wf.a + 1);
  } else {
    ver = ErF(N); vbp = BpF(N); vbz = BzF(N);
  }
  er += w * ver; ep += w * vep; ez += w * vez; br += w * vbr; bp += w * vbp; bz += w * vbz;
}

// (Simulation::gather)
GEM_HD inline EB gather(const Params& P, const FieldsV& F, int n1, double w1, int n2, double w2, double x, double y) {
  const double r = sqrt(x * x + y * y);
  double cs = 1.0, sn = 0.0;
  if (r > 0.0) { cs = x / r; sn = y / r; }
  const W wc = P.g.locC_lin(r), wf = P.g.locF_lin(r);
  const cplx eip(cs, sn);
  cplx em(1.0, 0.0);
  double Er = 0, Ep = 0, Ez = 0, Br = 0, Bp = 0, Bz = 0;
  for (int m = 0; m <= P.M; ++m) {
    cplx er, ep, ez, br, bp, bz;
    if (w1 != 0.0) accumulate(P.g, F, m, n1, w1, r, wc, wf, er, ep, ez, br, bp, bz);
    if (w2 != 0.0) accumulate(P.g, F, m, n2, w2, r, wc, wf, er, ep, ez, br, bp, bz);
    const double fac = (m == 0) ? 1.0 : 2.0;
    Er += fac * (er * em).re; Ep += fac * (ep * em).re;
    Ez += fac * (ez * em).re; Br += fac * (br * em).re;
    Bp += fac * (bp * em).re; Bz += fac * (bz * em).re;
    em = em * eip;
  }
  return {Er * cs - Ep * sn, Er * sn + Ep * cs, Ez, Br * cs - Bp * sn, Br * sn + Bp * cs, Bz};
}

// |E| as in the serial code (std::hypot of three arguments on the host)
GEM_HD inline double norm3(const EB& f) {
#if defined(__CUDA_ARCH__)
  return norm3d(f.Ex, f.Ey, f.Ez);
#else
  return std::hypot(f.Ex, f.Ey, f.Ez);
#endif
}

// ---------------------------------------------------------------- deposition
// add v to a current / density entry: atomic for shared arrays, plain for the
// private per-thread buffers of the CPU backend
template <bool Atomic> GEM_HD inline void addTo(cplx* a, const cplx& v) {
  if (Atomic) par::atomicAddC(a, v); else *a += v;
}
template <bool Atomic> GEM_HD inline void addTo(double* a, double v) {
  if (Atomic) par::atomicAddD(a, v); else *a += v;
}

// (Simulation::deposit); k = half-cell index in C (k0 = 0, nk = 1 for a buffer of one half-cell),
// kz = the half-cell in the window (its length h_kz)
template <bool Atomic>
GEM_HD inline void deposit(const Params& P, const CurrV& C, int k, int kz, double wk, double x, double y, double vx,
                           double vy, double vz, double Wq, bool ion) {
  if (!C.has(k) || wk == 0.0 || Wq == 0.0) return;
  const GridV& g = P.g;
  const int N = g.N;
  const double r = sqrt(x * x + y * y);
  double cs = 1.0, sn = 0.0;
  if (r > 0.0) { cs = x / r; sn = y / r; }
  const double vr = cs * vx + sn * vy, vp = -sn * vx + cs * vy;
  const W wc = g.locC(r), wf = g.locF(r);
  const double norm = Wq * wk / (2.0 * PI * P.zv.len(kz));
  const cplx emi(cs, -sn);
  cplx em(1.0, 0.0);
  for (int m = 0; m <= P.M; ++m) {
    auto addC = [&](int i, double sp, double sz) {
      const double f = norm / g.Vc[i];
      addTo<Atomic>(&C.jp[C.c(m, k, i)], f * sp * vp * em);
      addTo<Atomic>(&C.jz[C.c(m, k, i)], f * sz * vz * em);
    };
    if (wc.mode == 0) { addC(wc.a, wc.wa, wc.wa); addC(wc.a + 1, wc.wb, wc.wb); }
    else if (wc.mode == 2) addC(N - 1, 1.0, 1.0);
    else addC(0, 1.0, (m == 0) ? 1.0 : pow(r / g.c[0], double(m)));
    auto addF = [&](int i, double s) {
      if (i == 0) return;
      addTo<Atomic>(&C.jr[C.f(m, k, i)], norm * s / g.Vf[i] * vr * em);
    };
    if (wf.mode == 0) { addF(wf.a, wf.wa); addF(wf.a + 1, wf.wb); }
    else addF(N, 1.0);
    em = em * emi;
  }
  double* dens = ion ? C.rhoi : C.rho;
  auto addR = [&](int i, double s) { addTo<Atomic>(&dens[C.d(k, i)], norm * s / g.Vc[i]); };
  if (wc.mode == 0) { addR(wc.a, wc.wa); addR(wc.a + 1, wc.wb); }
  else if (wc.mode == 2) addR(N - 1, 1.0);
  else addR(0, 1.0);
}

// (Simulation::depositBeamParticle)
GEM_HD inline void depositBeam(const Params& P, const CurrV& C, const Particle& p) {
  const int nsub = P.beamDzMax > 0.0 ? (int)ceil(P.Delta / P.beamDzMax) : 1;
  double ux, uy, uz;
  velocityAtPosition(P.ext, p, P.Delta / (nsub > 1 ? nsub : 1), ux, uy, uz);
  const double gm = sqrt(1.0 + ux * ux + uy * uy + uz * uz);
  const double vx = ux / gm, vy = uy / gm, vz = uz / gm;
  if (vz <= 0.0) return;
  double f;
  const int j = P.zv.beamCell(p.zeta, f);
  const double Wq = p.q / vz;
  const bool ion = isIon(p.sp);
  deposit<true>(P, C, j - 1, j - 1, 1.0 - f, p.x, p.y, vx, vy, vz, Wq, ion);
  deposit<true>(P, C, j, j, f, p.x, p.y, vx, vy, vz, Wq, ion);
}

// ---------------------------------------------------------------- ionization
struct Ionizer {
  Particle* born;
  int* cnt;
  int bornCap;
  uint64_t key;  // ionKeySlice(...) of the pass (rng.hpp)
};

// (Simulation::ionize)
GEM_HD inline void ionize(const Params& P, Particle& p, double E1, double E0, double dt, const Ionizer& Z) {
  const int s = ionIndex(p.sp);
  const AdkV& R = P.adk[s];
  if (E1 < R.Emin_all && E0 < R.Emin_all) return;
  const uint64_t base = ionKeyParticle(Z.key, p.id);
  double tleft = dt;
  const int Z0 = p.Zi;
  unsigned draw = 0;
  const bool mixed = P.bound.ion && s == P.bound.sp;  // bound electrons (Simulation::ionize)
  double pg = 1.0, pe1 = 0.0, pe2 = 0.0;
  if (mixed && p.Zi == 0) boundPopulations(P.bound, P.g, p.x, p.y, pg, pe1, pe2);
  while (p.Zi < R.Zmax) {
    double w = 0.5 * (adkRate(R, p.Zi, E1) + adkRate(R, p.Zi, E0));
    if (mixed && p.Zi == 0)
      w = pg * w + pe1 * 0.5 * (adkRate(P.bound.adk[1], 0, E1) + adkRate(P.bound.adk[1], 0, E0)) +
          pe2 * 0.5 * (adkRate(P.bound.adk[2], 0, E1) + adkRate(P.bound.adk[2], 0, E0));
    if (!(w > 0.0)) break;
    const double tw = -log(1.0 - uniform01(base + draw++)) / w;
    if (tw > tleft) break;
    tleft -= tw;
    ++p.Zi;
    Particle e = p;
    e.q = -p.w;
    e.qm = -1.0;
    e.sp = SPECIES_IONIZED_BASE - s;
    e.Zi = 0;
    const int j = par::atomicFetchAdd(&Z.cnt[C_BORN], 1);
    if (j < Z.bornCap) Z.born[j] = e;
    else Z.cnt[C_OVERFLOW] = 1;
  }
  if (p.Zi != Z0) {
    p.q = p.Zi * p.w;
    p.qm = p.Zi / P.ions[s].mass;
  }
}

// (Simulation::ionizeAnalytic): sub-steps along the path, birth time, push of the freed electron to zeta1
GEM_HD inline void ionizeAnalytic(const Params& P, Particle& p, double x0, double y0, double z0, double zeta0,
                                  double vx, double vy, double vz, double dt, int nsub, const EB& f1, const EB& f0,
                                  double zeta1, const Ionizer& Z) {
  if (!(dt > 0.0)) return;
  const int s = ionIndex(p.sp);
  const AdkV& R = P.adk[s];
  const uint64_t base = ionKeyParticle(Z.key, p.id);
  unsigned draw = 0;
  const int Z0 = p.Zi;
  const bool mixed = P.bound.ion && s == P.bound.sp;
  double pg = 1.0, pe1 = 0.0, pe2 = 0.0;
  if (mixed && p.Zi == 0) boundPopulations(P.bound, P.g, x0, y0, pg, pe1, pe2);
  const double ds = dt / nsub;
  double X = -log(1.0 - uniform01(base + draw++));
  double Ea = 0.0;
  for (int j = 0; j <= nsub && p.Zi < R.Zmax; ++j) {
    // |E| at the end of sub-step j - 1 (grid field linear from f1 to f0, plus the pulses)
    const double tt = j * ds, a = tt / dt, b = 1.0 - a;
    EB F{b * f1.Ex + a * f0.Ex, b * f1.Ey + a * f0.Ey, b * f1.Ez + a * f0.Ez,
         b * f1.Bx + a * f0.Bx, b * f1.By + a * f0.By, b * f1.Bz + a * f0.Bz};
    const double zz = z0 + vz * tt, zt = zeta0 - (1.0 - vz) * tt;
    addAnalytic(P.an, x0 + vx * tt, y0 + vy * tt, zz, zz - zt, F);
    const double Eb = norm3(F);
    if (j == 0) { Ea = Eb; continue; }
    double used = 0.0;
    while (p.Zi < R.Zmax) {
      double w = 0.5 * (adkRate(R, p.Zi, Ea) + adkRate(R, p.Zi, Eb));
      if (mixed && p.Zi == 0)
        w = pg * w + pe1 * 0.5 * (adkRate(P.bound.adk[1], 0, Ea) + adkRate(P.bound.adk[1], 0, Eb)) +
            pe2 * 0.5 * (adkRate(P.bound.adk[2], 0, Ea) + adkRate(P.bound.adk[2], 0, Eb));
      if (!(w > 0.0)) break;
      if (X > w * (ds - used)) {
        X -= w * (ds - used);
        break;
      }
      used += X / w;
      const double tb = (j - 1) * ds + used, ab = tb / dt, bb = 1.0 - ab;
      ++p.Zi;
      Particle e = p;
      e.q = -p.w;
      e.qm = -1.0;
      e.sp = SPECIES_IONIZED_BASE - s;
      e.Zi = 0;
      e.x = x0 + vx * tb; e.y = y0 + vy * tb; e.z = z0 + vz * tb;
      e.zeta = zeta0 - (1.0 - vz) * tb;
      e.Zi = analyticStrongest(P.an, e.x, e.y, e.z, e.z - e.zeta);  // tag: the pulse that freed it
      const double hr = e.zeta - zeta1;
      if (hr > 0.0) {
        const EB fb{bb * f1.Ex + ab * f0.Ex, bb * f1.Ey + ab * f0.Ey, bb * f1.Ez + ab * f0.Ez,
                    bb * f1.Bx + ab * f0.Bx, bb * f1.By + ab * f0.By, bb * f1.Bz + ab * f0.Bz};
        const double ge = gammaOf(e), te = hr * ge / (ge - e.uz);
        int ns = analyticSubsteps(P.an, e.x, e.y, e.z, e.z - e.zeta, te, e.ux / ge, e.uy / ge, e.uz / ge);
        if (ns < 1) ns = 1;
        StreamResult o;
        analyticStreamPush(P.an, e, fb, hr, ns, 1e300, 0.0, o);
        e.x += o.vx * o.dt; e.y += o.vy * o.dt; e.z += o.vz * o.dt;
        e.ux = o.ux; e.uy = o.uy; e.uz = o.uz;
      }
      e.zeta = zeta1;
      const int k = par::atomicFetchAdd(&Z.cnt[C_BORN], 1);
      if (k < Z.bornCap) Z.born[k] = e;
      else Z.cnt[C_OVERFLOW] = 1;
      X = -log(1.0 - uniform01(base + draw++));
    }
    Ea = Eb;
  }
  if (p.Zi != Z0) {
    p.q = p.Zi * p.w;
    p.qm = p.Zi / P.ions[s].mass;
  }
}

// ---------------------------------------------------------------- pushers
// (Simulation::pushStreamParticle); F = fnew, C = c1s (deposit into its
// half-cell kdep: n for the shared array, 0 for a one-half-cell buffer)
template <bool Atomic>
GEM_HD inline void pushStream(const Params& P, const FieldsV& F, const CurrV& C, int kdep, Particle& p, int n,
                              double s1, double bound, const Ionizer& Z) {
  const double h = P.zv.len(n), zn = P.zv.node(n);
  const bool ion = isIon(p.sp);
  const IonV* I = (ion && p.sp != SPECIES_TRAPPED_ION) ? &P.ions[ionIndex(p.sp)] : nullptr;
  const double hl = (p.zeta >= P.zv.node(n + 1) - 1e-9 * h) ? h : fmax(0.0, p.zeta - zn);
  const double wm = 0.5 * hl / h;
  if (I && !I->mobile) {
    deposit<Atomic>(P, C, kdep, n, 1.0, p.x, p.y, 0.0, 0.0, 0.0, p.q * hl / P.Delta, true);
    const double zs = p.zeta;
    p.zeta = zn;
    const int na = (P.an.any() && I->ionization && p.Zi < I->Zmax)
                       ? analyticSubsteps(P.an, p.x, p.y, p.z, p.z - zs, hl, 0.0, 0.0, 0.0) : 0;
    if (na > 0) {
      const double w1 = (zs - zn) / h;
      const EB f1 = gather(P, F, n + 1, w1, n, 1.0 - w1, p.x, p.y);
      const EB f0 = gather(P, F, n, 1.0, n, 0.0, p.x, p.y);
      ionizeAnalytic(P, p, p.x, p.y, p.z, zs, 0.0, 0.0, 0.0, hl, na, f1, f0, zn, Z);
    } else if (I->ionization && p.Zi < I->Zmax && bound >= P.adk[ionIndex(p.sp)].Emin_all) {
      const double w1 = (zs - zn) / h;
      const EB f1 = gather(P, F, n + 1, w1, n, 1.0 - w1, p.x, p.y);
      const EB f0 = gather(P, F, n, 1.0, n, 0.0, p.x, p.y);
      ionize(P, p, norm3(f1), norm3(f0), hl, Z);
    }
    return;
  }
  const double g0 = gammaOf(p);
  const double omv0 = (g0 - p.uz) / g0;
  double dt0 = hl / omv0;
  const double xm = p.x + 0.5 * dt0 * p.ux / g0, ym = p.y + 0.5 * dt0 * p.uy / g0;
  const int na = P.an.any() ? analyticSubsteps(P.an, p.x, p.y, p.z, p.z - p.zeta, dt0, p.ux / g0, p.uy / g0, p.uz / g0)
                            : 0;
  const bool canIonize = I && I->ionization && p.Zi < I->Zmax;
  const bool ionizingAn = canIonize && na > 0;
  const bool ionizing = !ionizingAn && canIonize && bound >= P.adk[ionIndex(p.sp)].Emin_all;
  EB f, f1{}, f0{};
  if (ionizing || ionizingAn) {
    const double w1 = 2.0 * wm;
    f1 = gather(P, F, n + 1, w1, n, 1.0 - w1, xm, ym);
    f0 = gather(P, F, n, 1.0, n, 0.0, xm, ym);
    f = {0.5 * (f1.Ex + f0.Ex), 0.5 * (f1.Ey + f0.Ey), 0.5 * (f1.Ez + f0.Ez),
         0.5 * (f1.Bx + f0.Bx), 0.5 * (f1.By + f0.By), 0.5 * (f1.Bz + f0.Bz)};
  } else {
    f = gather(P, F, n + 1, wm, n, 1.0 - wm, xm, ym);
  }
  if (P.ext.any()) addExternal(P.ext, xm, ym, p.z + 0.5 * dt0 * p.uz / g0, f, dt0 * p.uz / g0);
  const double sTrap = s1 + P.trapExtra;
  double ux, uy, uz, vx, vy, vz, dt, zeta_end = zn;
  if (na > 0) {  // sub-steps with the analytic pulses
    StreamResult o;
    analyticStreamPush(P.an, p, f, hl, na, sTrap, trapGammaOf(p.sp, P.trapGamma, P.trapGammaIon), o);
    ux = o.ux; uy = o.uy; uz = o.uz; vx = o.vx; vy = o.vy; vz = o.vz; dt = o.dt;
    if (o.trapped) { zeta_end = o.zeta; p.status = 1; }
  } else {
    ux = p.ux; uy = p.uy; uz = p.uz;
    boris(ux, uy, uz, f, p.qm, dt0);
    double g1 = sqrt(1.0 + ux * ux + uy * uy + uz * uz);
    dt = 2.0 * hl / (omv0 + (g1 - uz) / g1);
    ux = p.ux; uy = p.uy; uz = p.uz;
    boris(ux, uy, uz, f, p.qm, dt);
    g1 = sqrt(1.0 + ux * ux + uy * uy + uz * uz);
    vx = 0.5 * (p.ux / g0 + ux / g1); vy = 0.5 * (p.uy / g0 + uy / g1); vz = 0.5 * (p.uz / g0 + uz / g1);
    if (p.z + vz * dt >= sTrap && g1 >= trapGammaOf(p.sp, P.trapGamma, P.trapGammaIon)) {
      const double dtp = fmax(0.0, (sTrap - p.z) / fmax(vz, 1e-3));
      ux = p.ux; uy = p.uy; uz = p.uz;
      boris(ux, uy, uz, f, p.qm, dtp);
      g1 = sqrt(1.0 + ux * ux + uy * uy + uz * uz);
      vx = 0.5 * (p.ux / g0 + ux / g1); vy = 0.5 * (p.uy / g0 + uy / g1);
      vz = 0.5 * (p.uz / g0 + uz / g1);
      dt = dtp;
      zeta_end = p.zeta - (1.0 - vz) * dtp;
      p.status = 1;
    }
  }
  const double xo = p.x, yo = p.y, zo = p.z, zetao = p.zeta;
  p.x += vx * dt; p.y += vy * dt;
  p.z = (p.status == 1) ? s1 : p.z + vz * dt;
  p.ux = ux; p.uy = uy; p.uz = uz;
  p.zeta = zeta_end;
  const double sw = sourceWeight(P.src, p.sp, p.id, zo + 0.5 * vz * dt);  // numerics.ionized_source_weight
  deposit<Atomic>(P, C, kdep, n, 1.0, 0.5 * (xo + p.x), 0.5 * (yo + p.y), vx, vy, vz, sw * p.q * dt / P.Delta, ion);
  if (hypot(p.x, p.y) >= P.rWall) p.status = 2;  // r_max, or the wall
  if (ionizing && p.status == 0) ionize(P, p, norm3(f1), norm3(f0), dt, Z);
  if (ionizingAn && p.status == 0) ionizeAnalytic(P, p, xo, yo, zo, zetao, vx, vy, vz, dt, na, f1, f0, zn, Z);
}

// one streaming particle in slice n (joins the march if it waits for its zeta)
template <bool Atomic>
GEM_HD inline void streamParticle(const Params& P, const FieldsV& F, const CurrV& C, int kdep, Particle& p, int n,
                                  double s1, double bound, const Ionizer& Z) {
  if (p.status == WAITING) {
    if (p.zeta > P.zv.node(n)) p.status = 0;
    else return;
  }
  if (p.status != 0) return;
  pushStream<Atomic>(P, F, C, kdep, p, n, s1, bound, Z);
}

// (Simulation::pushBeam, one particle); F = fold, or (1 - a2) F + a2 F2 (numerics.beam_field = mean)
GEM_HD inline void pushBeamParticle(const Params& P, const FieldsV& F, Particle& p, int nsub, double dz,
                                    unsigned long long* lcnt, const FieldsV& F2, double a2) {
  const double rmax = P.rWall;  // r_max, or the wall
  for (int sub = 0; sub < nsub && p.status == 0; ++sub) {
    double gm = gammaOf(p);
    const double vz = p.uz / gm;
    if (vz < P.vz_min) {
      p.status = 3;
      par::atomicAddU64(&lcnt[L_RESTREAM], 1ULL);
      if (isTrappedElectron(p.sp)) par::atomicAddU64(&lcnt[L_RESTREAM_TRAPPED], 1ULL);
      break;
    }
    const double dt = dz / vz;
    double w;
    const int na = P.zv.cell(p.zeta, w);
    if (na < 0 || na >= P.Nz) { p.status = 2; break; }
    EB f = gather(P, F, na, 1.0 - w, na + 1, w, p.x, p.y);
    if (a2 != 0.0) {
      const EB f2 = gather(P, F2, na, 1.0 - w, na + 1, w, p.x, p.y);
      const double b = 1.0 - a2;
      f = {b * f.Ex + a2 * f2.Ex, b * f.Ey + a2 * f2.Ey, b * f.Ez + a2 * f2.Ez,
           b * f.Bx + a2 * f2.Bx, b * f.By + a2 * f2.By, b * f.Bz + a2 * f2.Bz};
    }
    EB fr = f;  // radiation: the external field at the point, not averaged over the sub-step
    if (P.rad.model != RAD_OFF) addExternal(P.ext, p.x, p.y, p.z, fr);
    addExternal(P.ext, p.x, p.y, p.z, f, dz);
    if (P.an.any() && analyticBeamStep(P.an, p, f, dz, P.vay)) {  // analytic lasers: sub-steps
      decayStep(P.rad, p, gm, dt);
      if (p.zeta < 0.0 || hypot(p.x, p.y) >= rmax) p.status = 2;
      continue;
    }
    const double ux0 = p.ux, uy0 = p.uy, uz0 = p.uz, x0 = p.x, y0 = p.y, zeta0 = p.zeta, z0 = p.z;
    if (P.vay) vay(p.ux, p.uy, p.uz, f, p.qm, dt);
    else boris(p.ux, p.uy, p.uz, f, p.qm, dt);
    radiate(P.rad, p, ux0, uy0, uz0, x0, y0, zeta0, z0, fr, dt,
            P.rad.model != RAD_OFF ? radUndulatorFactor(P.ext, z0) : 1.0);
    decayStep(P.rad, p, gm, dt);
    gm = gammaOf(p);
    p.x += p.ux / gm * dt; p.y += p.uy / gm * dt;
    p.zeta += (p.uz / gm - 1.0) * dt;
    p.z += dz;
    if (p.zeta < 0.0 || hypot(p.x, p.y) >= rmax) p.status = 2;
  }
}

// (PipelineRun::pushBeamParticle): from sub-step p.sub; F2, a2 as above; returns true if the push must
// continue on the rank behind (zeta < lowZ; p.sub = the next sub-step), else p.sub = 0
GEM_HD inline bool pushBeamCont(const Params& P, const FieldsV& F, Particle& p, int nsub, double dz, double lowZ,
                                const FieldsV& F2, double a2) {
  const double rmax = P.rWall;
  for (int sub = p.sub; sub < nsub && p.status == 0; ++sub) {
    if (p.zeta < lowZ) { p.sub = sub; return true; }
    double gm = gammaOf(p);
    const double vz = p.uz / gm;
    if (vz < P.vz_min) { p.status = 3; break; }
    const double dt = dz / vz;
    double w;
    const int na = P.zv.cell(p.zeta, w);
    if (na < 0 || na >= P.Nz) { p.status = 2; break; }
    EB f = gather(P, F, na, 1.0 - w, na + 1, w, p.x, p.y);
    if (a2 != 0.0) {
      const EB f2 = gather(P, F2, na, 1.0 - w, na + 1, w, p.x, p.y);
      const double b = 1.0 - a2;
      f = {b * f.Ex + a2 * f2.Ex, b * f.Ey + a2 * f2.Ey, b * f.Ez + a2 * f2.Ez,
           b * f.Bx + a2 * f2.Bx, b * f.By + a2 * f2.By, b * f.Bz + a2 * f2.Bz};
    }
    EB fr = f;  // radiation: the external field at the point, not averaged over the sub-step
    if (P.rad.model != RAD_OFF) addExternal(P.ext, p.x, p.y, p.z, fr);
    addExternal(P.ext, p.x, p.y, p.z, f, dz);
    if (P.an.any() && analyticBeamStep(P.an, p, f, dz, P.vay)) {  // analytic lasers: sub-steps
      decayStep(P.rad, p, gm, dt);
      if (p.zeta < 0.0 || hypot(p.x, p.y) >= rmax) p.status = 2;
      continue;
    }
    const double ux0 = p.ux, uy0 = p.uy, uz0 = p.uz, x0 = p.x, y0 = p.y, zeta0 = p.zeta, z0 = p.z;
    if (P.vay) vay(p.ux, p.uy, p.uz, f, p.qm, dt);
    else boris(p.ux, p.uy, p.uz, f, p.qm, dt);
    radiate(P.rad, p, ux0, uy0, uz0, x0, y0, zeta0, z0, fr, dt,
            P.rad.model != RAD_OFF ? radUndulatorFactor(P.ext, z0) : 1.0);
    decayStep(P.rad, p, gm, dt);
    gm = gammaOf(p);
    p.x += p.ux / gm * dt; p.y += p.uy / gm * dt;
    p.zeta += (p.uz / gm - 1.0) * dt;
    p.z += dz;
    if (p.zeta < 0.0 || hypot(p.x, p.y) >= rmax) p.status = 2;
  }
  p.sub = 0;
  return false;
}

// ---------------------------------------------------------------- field solve
GEM_HD inline void thomas(const TriV& T, const cplx* rhs, cplx* x, cplx* dp) {
  dp[0] = rhs[T.i0] * T.den[0];
  for (int i = 1; i < T.n; ++i) dp[i] = (rhs[T.i0 + i] - T.a[i] * dp[i - 1]) * T.den[i];
  x[T.i0 + T.n - 1] = dp[T.n - 1];
  for (int i = T.n - 2; i >= 0; --i) x[T.i0 + i] = dp[i] - T.cp[i] * x[T.i0 + i + 1];
}

// Tridiagonal solve by the whole team: Thomas by the leader (P = 0) or the partition method (rows of a
// chunk eliminated by one thread each, the reduced system of 2P chunk-end unknowns by PCR over the team).
// The result does not depend on the team size. qd: n entries, u, v: 2P entries (scratch). Ends with a barrier.
// partSolveTeam: the partition branch alone, for real (TriV), complex (TriVC) or 2x2-block (BlkV) coefficients;
// Vec = cplx, or V2 for blocks. rhs and x may be the same array (rhs is read only before the first barrier).
template <class TV, class Vec>
GEM_HD inline void partSolveTeam(const Team& t, const TV& T, const Vec* rhs, Vec* x, Vec* qd, Vec* u, Vec* v) {
  const int P = T.P, R = 2 * T.P, n = T.n, i0 = T.i0;
  par::teamFor(t, P, [&](int k) {
    const int s = int((long)k * n / P), e = int((long)(k + 1) * n / P);
    qd[s + 1] = mulc(T.r[s + 1], rhs[i0 + s + 1]);
    for (int i = s + 2; i < e; ++i) qd[i] = mulc(T.r[i], rhs[i0 + i] - mulc(T.a[i], qd[i - 1]));
    for (int i = e - 3; i > s; --i) qd[i] = qd[i] - mulc(T.fc[i], qd[i + 1]);
    u[2 * k] = rhs[i0 + s] - mulc(T.cs[k], qd[s + 1]);
    u[2 * k + 1] = qd[e - 1];
  });
  t.barrier();
  int l = 0;
  for (int st = 1; st < R; st *= 2, ++l) {
    const auto *al = T.al + size_t(l) * R, *ga = T.ga + size_t(l) * R;
    par::teamFor(t, R, [&](int i) {
      Vec w = u[i];
      if (i - st >= 0) w = w + mulc(al[i], u[i - st]);
      if (i + st < R) w = w + mulc(ga[i], u[i + st]);
      v[i] = w;
    });
    t.barrier();
    Vec* tmp = u; u = v; v = tmp;
  }
  par::teamFor(t, P, [&](int k) {
    const int s = int((long)k * n / P), e = int((long)(k + 1) * n / P);
    const Vec xs = mulc(T.fbi[2 * k], u[2 * k]), xe = mulc(T.fbi[2 * k + 1], u[2 * k + 1]);
    x[i0 + s] = xs;
    x[i0 + e - 1] = xe;
    for (int i = s + 1; i < e - 1; ++i) x[i0 + i] = qd[i] - mulc(T.qa[i], xs) - mulc(T.qc[i], xe);
  });
  t.barrier();
}
GEM_HD inline void triSolveTeam(const Team& t, const TriV& T, const cplx* rhs, cplx* x, cplx* qd, cplx* u, cplx* v) {
  if (T.P == 0) {
    if (t.leader()) thomas(T, rhs, x, qd);
    t.barrier();
    return;
  }
  partSolveTeam(t, T, rhs, x, qd, u, v);
}

constexpr int SOLVE_SCRATCH = 34;  // arrays of N+1 per mode (20; 14 more with a dielectric)

// numerics.theta_stiff (FieldSolver::lapRows, thetaApply, stiffSolve), run by one thread
GEM_HD inline void lapRowsDev(const double* la, const double* lb, const double* lc, int i0, int n, const cplx* x,
                              cplx* y) {
  for (int r = 0; r < n; ++r) {
    const int i = i0 + r;
    cplx s = lb[r] * x[i];
    if (r > 0) s = s + la[r] * x[i - 1];
    if (r + 1 < n) s = s + lc[r] * x[i + 1];
    y[i] = s;
  }
}
GEM_HD inline void thomasRaw(const double* a, const double* cp, const double* den, int i0, int n, const cplx* rhs,
                             cplx* x, cplx* dp) {
  dp[0] = rhs[i0] * den[0];
  for (int i = 1; i < n; ++i) dp[i] = (rhs[i0 + i] - a[i] * dp[i - 1]) * den[i];
  x[i0 + n - 1] = dp[n - 1];
  for (int i = n - 2; i >= 0; --i) x[i0 + i] = dp[i] - cp[i] * x[i0 + i + 1];
}
GEM_HD inline void band5Dev(const cplx* A, int n, cplx* x) {  // Banded5::solve
  for (int i = 0; i < n; ++i)
    for (int p = -2; p <= -1; ++p)
      if (i + p >= 0) x[i] -= A[size_t(i) * 5 + size_t(p + 2)] * x[i + p];
  for (int i = n - 1; i >= 0; --i) {
    for (int k = 1; k <= 2; ++k)
      if (i + k < n) x[i] -= A[size_t(i) * 5 + size_t(k + 2)] * x[i + k];
    x[i] = x[i] * A[size_t(i) * 5 + 2];
  }
}

// numerics.beam_consistent (Simulation::beamFlux): the change of the j_z deposit of one beam particle between the
// positions a (start of the radial flux) and b (first push of s^1), zeta weights averaged over both
GEM_HD inline void fluxDeposit(const Params& P, const CurrV& D, const Particle& a, const Particle& b) {
  const GridV& g = P.g;
  const int N = g.N;
  double fa, fb;
  const int ja = P.zv.beamCell(a.zeta, fa), jb = P.zv.beamCell(b.zeta, fb);
  const int ks[4] = {ja - 1, ja, jb - 1, jb};
  const double wk[4] = {0.5 * (1.0 - fa), 0.5 * fa, 0.5 * (1.0 - fb), 0.5 * fb};
  const double ra = sqrt(a.x * a.x + a.y * a.y), rb = sqrt(b.x * b.x + b.y * b.y);
  const cplx ea = (ra > 0.0) ? cplx(a.x / ra, -a.y / ra) : cplx(1.0, 0.0);
  const cplx eb = (rb > 0.0) ? cplx(b.x / rb, -b.y / rb) : cplx(1.0, 0.0);
  const W wa = g.locC(ra), wb = g.locC(rb);
  cplx pa(1.0, 0.0), pb(1.0, 0.0);
  for (int m = 0; m <= P.M; ++m) {
    auto add = [&](int c, cplx v) {
      for (int t = 0; t < 4; ++t) {
        const int k = ks[t];
        if (k < 0 || k >= P.Nz || !D.has(k) || wk[t] == 0.0) continue;
        par::atomicAddC(&D.jz[D.c(m, k, c)], (b.q * wk[t] / (2.0 * PI * P.zv.len(k) * g.Vc[c])) * v);
      }
    };
    auto both = [&](const W& w, double r, cplx ph, double sign) {
      if (w.mode == 0) { add(w.a, (sign * w.wa) * ph); add(w.a + 1, (sign * w.wb) * ph); }
      else if (w.mode == 2) add(N - 1, sign * ph);
      else add(0, (sign * ((m == 0) ? 1.0 : pow(r / g.c[0], double(m)))) * ph);
    };
    both(wb, rb, pb, 1.0);
    both(wa, ra, pa, -1.0);
    pa = pa * ea;
    pb = pb * eb;
  }
}

// plasma.smooth_length (SourceFilter, smoothing.cpp): factorized filters per mode
struct FiltV {
  int on, N;
  const cplx* band;   // per mode 5 (2N+1): LU of 1 - a^2 Lap_vec, offsets -2..+2 per row (1/diagonal)
  const double *sa, *scp, *sden;  // per mode N: Thomas factors of 1 - a^2 Lap_m
  int part;         // 1: partition method on all threads of the team (numerics.tridiag = partition)
  const BlkV* vb;   // per mode: the vector filter (blocks)
  const TriV* sv;   // per mode: the scalar filter
};

GEM_HD inline void filterScalarDev(const FiltV& F, int m, cplx* f, cplx* w) {
  const int N = F.N;
  const double *a = F.sa + size_t(m) * N, *cp = F.scp + size_t(m) * N, *den = F.sden + size_t(m) * N;
  w[0] = f[0] * den[0];
  for (int i = 1; i < N; ++i) w[i] = (f[i] - a[i] * w[i - 1]) * den[i];
  f[N - 1] = w[N - 1];
  for (int i = N - 2; i >= 0; --i) f[i] = w[i] - cp[i] * f[i + 1];
}

// scratch of filterTeam per team (cplx entries)
GEM_HD inline size_t filtScratchSize(int N) { return 10 * (size_t(N) + 1); }

// the same filter on all threads of the team (F.part: block partition method for the vector filter, partition
// method for the scalar one); x: filtScratchSize entries
GEM_HD inline void filterTeamPart(const Team& t, const FiltV& F, int m, int n, const CurrV& c, cplx* x) {
  const int N = F.N, L = N + 1;
  cplx *xv = x, *qv = x + 2 * L, *uv = x + 4 * L, *vv = x + 5 * L;  // vector: 2L entries, blocks
  cplx *y = x + 6 * L, *qd = x + 7 * L, *u = x + 8 * L, *v = x + 9 * L;
  par::teamFor(t, 2 * L, [&](int k) {
    const int i = k / 2;
    xv[k] = (k & 1) ? (i < N ? c.jp[c.c(m, n, i)] : cplx()) : c.jr[c.f(m, n, i)];
  });
  t.barrier();
  partSolveTeam(t, F.vb[m], reinterpret_cast<const V2*>(xv), reinterpret_cast<V2*>(xv), reinterpret_cast<V2*>(qv),
                reinterpret_cast<V2*>(uv), reinterpret_cast<V2*>(vv));
  par::teamFor(t, N, [&](int i) {
    c.jr[c.f(m, n, i + 1)] = xv[2 * (i + 1)];
    c.jp[c.c(m, n, i)] = xv[2 * i + 1];
  });
  par::teamFor(t, N, [&](int i) { y[i] = c.jz[c.c(m, n, i)]; });
  t.barrier();
  partSolveTeam(t, F.sv[m], y, y, qd, u, v);
  par::teamFor(t, N, [&](int i) { c.jz[c.c(m, n, i)] = y[i]; });
  if (m == 0)
    for (int k = 0; k < 2; ++k) {
      double* d = (k == 0 ? c.rho : c.rhoi) + c.d(n, 0);
      t.barrier();
      par::teamFor(t, N, [&](int i) { y[i] = cplx(d[i]); });
      t.barrier();
      partSolveTeam(t, F.sv[0], y, y, qd, u, v);
      par::teamFor(t, N, [&](int i) { d[i] = y[i].re; });
    }
}

// smooth the streaming currents of half-cell n, mode m (leader of one team; Simulation::smoothStream); with F.part
// launchFilter runs filterTeamPart instead
GEM_HD inline void filterTeam(const Team& t, const FiltV& F, int m, int n, const CurrV& c, cplx* x) {
  if (!t.leader()) return;
  const int N = F.N, nb = 2 * N + 1;
  cplx* w = x + nb;
  cplx* y = w + N;
  for (int i = 0; i <= N; ++i) x[2 * i] = c.jr[c.f(m, n, i)];
  for (int i = 0; i < N; ++i) x[2 * i + 1] = c.jp[c.c(m, n, i)];
  const cplx* A = F.band + size_t(m) * 5 * nb;
  for (int i = 0; i < nb; ++i)
    for (int p = -2; p <= -1; ++p)
      if (i + p >= 0) x[i] -= A[size_t(i) * 5 + size_t(p + 2)] * x[i + p];
  for (int i = nb - 1; i >= 0; --i) {
    for (int k = 1; k <= 2; ++k)
      if (i + k < nb) x[i] -= A[size_t(i) * 5 + size_t(k + 2)] * x[i + k];
    x[i] = x[i] * A[size_t(i) * 5 + 2];  // reciprocal of the diagonal (Banded5::factor)
  }
  for (int i = 1; i <= N; ++i) c.jr[c.f(m, n, i)] = x[2 * i];
  for (int i = 0; i < N; ++i) c.jp[c.c(m, n, i)] = x[2 * i + 1];
  for (int i = 0; i < N; ++i) y[i] = c.jz[c.c(m, n, i)];
  filterScalarDev(F, m, y, w);
  for (int i = 0; i < N; ++i) c.jz[c.c(m, n, i)] = y[i];
  if (m == 0)
    for (int k = 0; k < 2; ++k) {
      double* d = (k == 0 ? c.rho : c.rhoi) + c.d(n, 0);
      for (int i = 0; i < N; ++i) y[i] = cplx(d[i]);
      filterScalarDev(F, 0, y, w);
      for (int i = 0; i < N; ++i) d[i] = y[i].re;
    }
}

// one team per mode: filterTeamPart (F.part) or filterTeam, each in a kernel of its own (see filterTeam)
inline void launchFilter(int M, int N, const FiltV& F, int n, const CurrV& c, cplx* fs) {
  if (F.part)
    par::teams(M + 1, GEM_LAMBDA(const Team& t) {
      filterTeamPart(t, F, t.league, n, c, fs + size_t(t.league) * filtScratchSize(N));
    });
  else
    par::teams(M + 1, GEM_LAMBDA(const Team& t) {
      filterTeam(t, F, t.league, n, c, fs + size_t(t.league) * filtScratchSize(N));
    });
}

// (FieldSolver::solveSlice for mode m, slice n, with the current sums of
//  Simulation::step); one team per mode
GEM_HD inline void solveSliceTeam(const Team& t, const Params& P, int m, int n, const FieldsV& fo, const FieldsV& fn,
                                  const CurrV& c0b, const CurrV& c0s, const CurrV& c1b, const CurrV& c1s,
                                  const cplx* predR, const cplx* predP, const TriV* Tf, const TriV* Tc,
                                  cplx* scratch, const CurrV fl) {
  const int N = P.N;
  const GridV& g = P.g;
  const double D = P.Delta, h = P.zv.len(n);
  const int T = P.cls[n] * (P.M + 1) + m;  // matrices of this slice and mode
  const cplx im(0.0, double(m));
  const cplx *Rr0 = &fo.Rr[fo.f(m, n, 0)], *Rp0 = &fo.Rp[fo.c(m, n, 0)];
  const cplx *e0 = &fo.Ez[fo.c(m, n, 0)], *b0 = &fo.Bz[fo.f(m, n, 0)];
  const cplx *Rr1 = &fn.Rr[fn.f(m, n + 1, 0)], *Lr1 = &fn.Lr[fn.f(m, n + 1, 0)];
  const cplx *Rp1 = &fn.Rp[fn.c(m, n + 1, 0)], *Lp1 = &fn.Lp[fn.c(m, n + 1, 0)];
  const cplx *e1 = &fn.Ez[fn.c(m, n + 1, 0)], *b1 = &fn.Bz[fn.f(m, n + 1, 0)];
  cplx *Rr = &fn.Rr[fn.f(m, n, 0)], *Lr = &fn.Lr[fn.f(m, n, 0)];
  cplx *Rp = &fn.Rp[fn.c(m, n, 0)], *Lp = &fn.Lp[fn.c(m, n, 0)];
  cplx *e = &fn.Ez[fn.c(m, n, 0)], *b = &fn.Bz[fn.f(m, n, 0)];
  const int L = N + 1;
  cplx *Er1 = scratch, *Bp1 = scratch + L, *Ep1 = scratch + 2 * L, *Br1 = scratch + 3 * L;
  cplx *Pr = scratch + 4 * L, *Qr = scratch + 5 * L, *Pp = scratch + 6 * L, *Qp = scratch + 7 * L;
  cplx *tf1 = scratch + 8 * L, *tc1 = scratch + 9 * L, *rf = scratch + 10 * L, *rc = scratch + 11 * L;
  cplx* dp = scratch + 12 * L;
  cplx *pu = scratch + 13 * L, *pv = scratch + 14 * L;  // partition: reduced system (2P <= L/4 entries)
  cplx *e0t = scratch + 15 * L, *b0t = scratch + 16 * L, *et = scratch + 17 * L, *bt = scratch + 18 * L;
  cplx* sx = scratch + 19 * L;

  // four-point current sums and j^1 (Simulation::step), weighted by the
  // interpolation to slice n (last slice n = 0: half-cell -1 := half-cell 0)
  const int nm = (n > 0) ? n - 1 : 0;
  const double wl = P.zv.wLo(n), wh = P.zv.wHi(n);
  const double th1 = 2.0 * P.theta, th0 = 2.0 - th1;  // 1, 1 for the trapezoid
  // numerics.beam_consistent (Simulation::march): beam currents of half-cell k as the R update uses them, and their
  // mean over the slices n, n+1 for the half-cell equations
  const bool cons = P.consistent != 0;
  auto inK = [&](int k) { return k >= 0 && k < P.Nz && c1b.has(k); };
  auto bjr = [&](int k, int i) -> cplx { return inK(k) ? fl.jr[fl.f(m, k, i)] : cplx(); };
  auto bjp = [&](int k, int i) -> cplx {
    return inK(k) ? 0.5 * (th0 * c0b.jp[c0b.c(m, k, i)] + th1 * c1b.jp[c1b.c(m, k, i)]) : cplx();
  };
  auto bjz = [&](int k, int i) -> cplx { return inK(k) ? c1b.jz[c1b.c(m, k, i)] : cplx(); };
  const double s0w = 0.25 * P.zv.wLo(n), s1w = 0.25 * (P.zv.wHi(n) + (n + 1 < P.Nz ? P.zv.wLo(n + 1) : 1.0)),
               s2w = 0.25 * (n + 1 < P.Nz ? P.zv.wHi(n + 1) : 0.0);
  auto Jr = [&](int i) {
    const cplx a = c0b.jr[c0b.f(m, nm, i)] + c0s.jr[c0s.f(m, nm, i)];
    const cplx pr = (n > 0) ? predR[m * (N + 1) + i] : c1b.jr[c1b.f(m, 0, i)] + c1s.jr[c1s.f(m, 0, i)];
    cplx s = th0 * (wl * a + wh * c0b.jr[c0b.f(m, n, i)] + wh * c0s.jr[c0s.f(m, n, i)]) +
             th1 * (wl * pr + wh * c1b.jr[c1b.f(m, n, i)] + wh * c1s.jr[c1s.f(m, n, i)]);
    if (cons)  // beam part: the charge-conserving flux of the step
      s = s + 2.0 * (wl * bjr(nm, i) + wh * bjr(n, i)) -
          th0 * (wl * c0b.jr[c0b.f(m, nm, i)] + wh * c0b.jr[c0b.f(m, n, i)]) -
          th1 * (wl * c1b.jr[c1b.f(m, nm, i)] + wh * c1b.jr[c1b.f(m, n, i)]);
    if (P.bound.on) {  // bound electrons: slice current of both levels (Simulation::march)
      const size_t k = size_t(m) * (N + 1) + i;
      s += 4.0 * ((1.0 - P.theta) * P.bound.J0r[k] + P.theta * P.bound.J1r[k]);
    }
    return s;
  };
  auto Jp = [&](int i) {
    const cplx a = c0b.jp[c0b.c(m, nm, i)] + c0s.jp[c0s.c(m, nm, i)];
    const cplx pr = (n > 0) ? predP[m * N + i] : c1b.jp[c1b.c(m, 0, i)] + c1s.jp[c1s.c(m, 0, i)];
    cplx s = th0 * (wl * a + wh * c0b.jp[c0b.c(m, n, i)] + wh * c0s.jp[c0s.c(m, n, i)]) +
             th1 * (wl * pr + wh * c1b.jp[c1b.c(m, n, i)] + wh * c1s.jp[c1s.c(m, n, i)]);
    if (P.bound.on) {
      const size_t k = size_t(m) * N + i;
      s += 4.0 * ((1.0 - P.theta) * P.bound.J0p[k] + P.theta * P.bound.J1p[k]);
    }
    return s;
  };
  auto jr1 = [&](int i) {
    const cplx b = cons ? s0w * bjr(n - 1, i) + s1w * bjr(n, i) + s2w * bjr(n + 1, i) : c1b.jr[c1b.f(m, n, i)];
    cplx s = b + c1s.jr[c1s.f(m, n, i)];
    if (P.bound.on) s += P.bound.Hr[size_t(m) * (N + 1) + i];  // bound electrons: half-cell current
    return s;
  };
  auto jp1 = [&](int i) {
    const cplx b = cons ? s0w * bjp(n - 1, i) + s1w * bjp(n, i) + s2w * bjp(n + 1, i) : c1b.jp[c1b.c(m, n, i)];
    cplx s = b + c1s.jp[c1s.c(m, n, i)];
    if (P.bound.on) s += P.bound.Hp[size_t(m) * N + i];
    return s;
  };
  auto jz1 = [&](int i) {
    const cplx b = cons ? s0w * bjz(n - 1, i) + s1w * bjz(n, i) + s2w * bjz(n + 1, i) : c1b.jz[c1b.c(m, n, i)];
    return b + c1s.jz[c1s.c(m, n, i)];
  };
  // numerics.theta_stiff (FieldSolver::thetaApply, stiffSolve), by the team leader
  const StiffV& S = P.stiff;
  const bool stiff = S.on != 0;
  const int fi0 = (m == 0) ? 0 : 1, fnr = N - fi0;
  auto thetaApply = [&](bool faces, bool one, const cplx* x, cplx* y) {
    const int i0 = faces ? fi0 : 0, nr = faces ? fnr : N, len = faces ? N + 1 : N;
    const size_t lm = size_t(m) * N, tn = size_t(T) * N;
    if (one) {
      for (int r = 0; r < nr; ++r) sx[i0 + r] = (1.0 - P.theta) * x[i0 + r];
    } else {
      lapRowsDev((faces ? S.lfa : S.lca) + lm, (faces ? S.lfb : S.lcb) + lm, (faces ? S.lfc : S.lcc) + lm, i0, nr, x,
                 sx);
      for (int r = 0; r < nr; ++r) sx[i0 + r] = P.theta * x[i0 + r] - S.a[T] * sx[i0 + r];
    }
    for (int i = 0; i < len; ++i) y[i] = cplx();
    thomasRaw((faces ? S.sfa : S.sca) + tn, (faces ? S.sfcp : S.sccp) + tn, (faces ? S.sfden : S.scden) + tn, i0, nr,
              sx, y, dp);
  };
  auto stiffSolve = [&](bool faces, const cplx* rhs, cplx* x) {
    const int i0 = faces ? fi0 : 0, nr = faces ? fnr : N;
    const size_t lm = size_t(m) * N;
    lapRowsDev((faces ? S.lfa : S.lca) + lm, (faces ? S.lfb : S.lcb) + lm, (faces ? S.lfc : S.lcc) + lm, i0, nr, rhs,
               sx);
    for (int r = 0; r < nr; ++r) x[i0 + r] = rhs[i0 + r] - S.a[T] * sx[i0 + r];
    band5Dev((faces ? S.bf : S.bc) + size_t(T) * 5 * N, nr, x + i0);
  };
  // the same two operations on all threads of the team (S.part: partition method); each ends with a barrier.
  // y = Lap x on the rows, as lapRowsDev (same order of the sums)
  auto lapRow = [&](bool faces, int r, int nr, const cplx* x) -> cplx {
    const size_t lm = size_t(m) * N;
    const double *la = (faces ? S.lfa : S.lca) + lm, *lb = (faces ? S.lfb : S.lcb) + lm,
                 *lc = (faces ? S.lfc : S.lcc) + lm;
    const int i = (faces ? fi0 : 0) + r;
    cplx s = lb[r] * x[i];
    if (r > 0) s = s + la[r] * x[i - 1];
    if (r + 1 < nr) s = s + lc[r] * x[i + 1];
    return s;
  };
  auto thetaApplyTeam = [&](bool faces, bool one, const cplx* x, cplx* y) {
    const int i0 = faces ? fi0 : 0, nr = faces ? fnr : N, len = faces ? N + 1 : N;
    const double aT = S.a[T];
    par::teamFor(t, nr, [&](int r) {
      sx[i0 + r] = one ? (1.0 - P.theta) * x[i0 + r] : P.theta * x[i0 + r] - aT * lapRow(faces, r, nr, x);
    });
    par::teamFor(t, len, [&](int i) { y[i] = cplx(); });
    t.barrier();
    partSolveTeam(t, S.sT[2 * T + (faces ? 1 : 0)], sx, y, dp, pu, pv);
  };
  auto stiffSolveTeam = [&](bool faces, const cplx* rhs, cplx* x) {
    const int i0 = faces ? fi0 : 0, nr = faces ? fnr : N;
    const double aT = S.a[T];
    cplx* tmp = scratch + 20 * L;  // (no dielectric with theta_stiff: arrays 20.. are free)
    par::teamFor(t, nr, [&](int r) { sx[i0 + r] = rhs[i0 + r] - aT * lapRow(faces, r, nr, rhs); });
    t.barrier();
    const TriVC* F = S.fT + 4 * size_t(T) + 2 * (faces ? 1 : 0);
    partSolveTeam(t, F[0], sx, tmp, dp, pu, pv);  // al2 (Lap - lambda_+) tmp = S rhs
    partSolveTeam(t, F[1], tmp, x, dp, pu, pv);   // (Lap - lambda_-) x = tmp
  };

  // discrete operators (FieldSolver::opG ... opCB), one entry each
  auto opG = [&](const cplx* x, int i) -> cplx {  // ghost at P.wR (c_N, or the wall: x[K] = E_z there)
    if (i == 0 || i > P.wK) return cplx();
    const cplx xi = (i < P.wK || P.wNeu) ? x[i] : cplx();
    return (xi - x[i - 1]) / ((i < P.wK ? g.c[i] : P.wR) - g.c[i - 1]);
  };
  auto opg = [&](const cplx* x, int i) { return (x[i + 1] - x[i]) / (g.rho[i + 1] - g.rho[i]); };
  auto opMf = [&](const cplx* x, int i) -> cplx {
    if (i == 0) return cplx();
    return (im / g.rho[i]) * x[i];
  };
  auto opCE = [&](const cplx* Er, const cplx* Ep, int i) -> cplx {
    if (i == 0) return g.c[0] * Ep[0] / g.Af[0];
    if (i == N || i > P.wK) return cplx();
    if (i == P.wK) return (cplx() - g.c[i - 1] * Ep[i - 1]) / P.wAf - (im / g.rho[i]) * Er[i];  // E_phi = 0 at the wall
    return (g.c[i] * Ep[i] - g.c[i - 1] * Ep[i - 1]) / g.Af[i] - (im / g.rho[i]) * Er[i];
  };
  auto opCB = [&](const cplx* Bp, const cplx* Br, int i) -> cplx {
    const cplx inner = (i == 0) ? cplx() : g.rho[i] * Bp[i];
    return (g.rho[i + 1] * Bp[i + 1] - inner) / g.Ac[i] - (im / g.c[i]) * Br[i];
  };

  par::teamFor(t, N + 1, [&](int i) { Er1[i] = 0.5 * (Rr1[i] + Lr1[i]); Bp1[i] = 0.5 * (Rr1[i] - Lr1[i]); });
  par::teamFor(t, N, [&](int i) { Ep1[i] = 0.5 * (Rp1[i] + Lp1[i]); Br1[i] = 0.5 * (Lp1[i] - Rp1[i]); });
  // known parts P (level s^0) and Q (from zeta_1); theta_stiff: with (1 - Theta) e0, (1 - Theta) b0
  const cplx *e0u = e0, *b0u = b0;
  double w0 = 1.0 - P.theta;
  if (stiff && S.part) {
    thetaApplyTeam(false, true, e0, e0t);
    thetaApplyTeam(true, true, b0, b0t);
    e0u = e0t; b0u = b0t; w0 = 1.0;
  } else if (stiff) {
    if (t.leader()) {
      thetaApply(false, true, e0, e0t);
      thetaApply(true, true, b0, b0t);
    }
    t.barrier();
    e0u = e0t; b0u = b0t; w0 = 1.0;
  }
  par::teamFor(t, N + 1, [&](int i) {
    if (i == 0) { Pr[0] = cplx(); Qr[0] = cplx(); return; }
    Pr[i] = Rr0[i] + w0 * D * (opG(e0u, i) + opMf(b0u, i)) - 0.25 * D * Jr(i);
    Qr[i] = Lr1[i] - 0.25 * h * (opG(e1, i) - opMf(b1, i)) - 0.5 * h * jr1(i);
  });
  par::teamFor(t, N, [&](int i) {
    Pp[i] = Rp0[i] + w0 * D * ((im / g.c[i]) * e0u[i] - opg(b0u, i)) - 0.25 * D * Jp(i);
    Qp[i] = Lp1[i] - 0.25 * h * ((im / g.c[i]) * e1[i] + opg(b1, i)) - 0.5 * h * jp1(i);
  });
  t.barrier();
  if (P.diel.on) {  // dielectric (FieldSolver::solveSliceDiel, the same operations in the same order)
    const DielV& Dv = P.diel;
    cplx *Pkr = scratch + 20 * L, *Qkr = scratch + 21 * L, *Pkp = scratch + 22 * L, *Qkp = scratch + 23 * L;
    cplx *Knr = scratch + 24 * L, *Knp = scratch + 25 * L;
    cplx *kRr = scratch + 26 * L, *kLr = scratch + 27 * L, *kRp = scratch + 28 * L, *kLp = scratch + 29 * L;
    cplx *kEr = scratch + 30 * L, *kEp = scratch + 31 * L, *xs = scratch + 32 * L;  // xs: 2N+1 entries
    const size_t npf = size_t(P.M + 1) * (N + 1), npc = size_t(P.M + 1) * N;
    const size_t of = size_t(m) * (N + 1), oc = size_t(m) * N;
    const int pn = n & 1, pa = (n + 1) & 1;
    const cplx *J0r = Dv.J0r + pn * npf, *J0p = Dv.J0p + pn * npc;
    const cplx *J1ra = Dv.J1r + pa * npf, *J1pa = Dv.J1p + pa * npc;
    cplx *J1r = Dv.J1r + pn * npf, *J1p = Dv.J1p + pn * npc;
    const double w0d = 1.0 - P.theta, tD = P.theta * D, al = 0.5 * tD - 0.125 * h, be = 0.5 * tD + 0.125 * h;
    par::teamFor(t, N + 1, [&](int i) {
      const double x = Dv.chiF1[i];
      const cplx E1 = Er1[i];
      const cplx Kn = -1.0 * J1ra[of + i] - (2.0 * x / h) * E1;
      Knr[i] = Kn;
      Pkr[i] = (i == 0) ? cplx() : Pr[i] - D * (w0d * J0r[of + i] + P.theta * Kn);
      Qkr[i] = (i == 0) ? cplx() : Qr[i] + 0.5 * x * E1;
      tf1[i] = cplx();  // b = 0 and e = the wall value only: the known parts
      tc1[i] = cplx();
    });
    par::teamFor(t, N, [&](int i) {
      const double x = Dv.chiC1[i];
      const cplx E1 = Ep1[i];
      const cplx Kn = -1.0 * J1pa[oc + i] - (2.0 * x / h) * E1;
      Knp[i] = Kn;
      Pkp[i] = Pp[i] - D * (w0d * J0p[oc + i] + P.theta * Kn);
      Qkp[i] = Qp[i] + 0.5 * x * E1;
    });
    const bool slopedD = P.wNeu && P.wSlope != 0.0;
    const cplx ewD = slopedD ? -P.wSlope * 0.5 * (Rr0[P.wK] + fo.Lr[fo.f(m, n, P.wK)]) : cplx();
    t.barrier();
    if (P.wNeu && t.leader()) tc1[P.wK] = ewD;
    t.barrier();
    // transverse fields of (e, b) and the known parts (FieldSolver::dielTransverse)
    auto trans = [&](const cplx* ee, const cplx* bb, cplx* oRr, cplx* oLr, cplx* oRp, cplx* oLp, cplx* oEr,
                     cplx* oEp) {
      par::teamFor(t, N + 1, [&](int i) {
        if (i == 0) { oRr[0] = cplx(); oLr[0] = cplx(); oEr[0] = cplx(); return; }
        const double x = Dv.chiF1[i], mu = 1.0 / (1.0 + tD * x / h + 0.25 * x);
        const cplx A = opG(ee, i), B = opMf(bb, i);
        const cplx E = mu * (0.5 * (Pkr[i] + Qkr[i]) + al * A + be * B);
        oEr[i] = E;
        oRr[i] = Pkr[i] + tD * (A + B) - (2.0 * tD * x / h) * E;
        oLr[i] = Qkr[i] - 0.25 * h * (A - B) - 0.5 * x * E;
      });
      par::teamFor(t, N, [&](int i) {
        const double x = Dv.chiC1[i], mu = 1.0 / (1.0 + tD * x / h + 0.25 * x);
        const cplx A = (im / g.c[i]) * ee[i], B = -1.0 * opg(bb, i);
        const cplx E = mu * (0.5 * (Pkp[i] + Qkp[i]) + al * A + be * B);
        oEp[i] = E;
        oRp[i] = Pkp[i] + tD * (A + B) - (2.0 * tD * x / h) * E;
        oLp[i] = Qkp[i] - 0.25 * h * (A - B) - 0.5 * x * E;
      });
      t.barrier();
    };
    trans(tc1, tf1, kRr, kLr, kRp, kLp, kEr, kEp);
    par::teamFor(t, N + 1, [&](int i) { rf[i] = 0.5 * (kRr[i] - kLr[i]); });  // known B_phi
    par::teamFor(t, N, [&](int i) { rc[i] = 0.5 * (kLp[i] - kRp[i]); });      // known B_r
    t.barrier();
    // right-hand sides, interleaved; decoupled rows 0 (FieldSolver::rowInB, rowInE)
    par::teamFor(t, N + 1, [&](int i) {
      const bool in = !(i > P.wK || (i == P.wK && !P.wNeu) || (m > 0 && i == 0));
      xs[2 * i] = in ? 16.0 * b1[i] - 8.0 * h * (opCE(Er1, Ep1, i) + opCE(kEr, kEp, i)) : cplx();
    });
    par::teamFor(t, N, [&](int i) {
      xs[2 * i + 1] = (i < P.wK) ? 16.0 * (1.0 + Dv.chiC1[i]) * e1[i] +
                                       8.0 * h * (opCB(Bp1, Br1, i) + opCB(rf, rc, i)) - 16.0 * h * jz1(i)
                                 : cplx();
    });
    t.barrier();
    if (Dv.part) {  // block partition method on all threads (xs[2N+1]: the padding row, identity)
      if (t.leader()) xs[2 * N + 1] = cplx();
      t.barrier();
      V2* xv = reinterpret_cast<V2*>(xs);
      partSolveTeam(t, Dv.bb[T], xv, xv, reinterpret_cast<V2*>(scratch + 15 * L), reinterpret_cast<V2*>(scratch + 17 * L),
                    reinterpret_cast<V2*>(scratch + 18 * L));  // (theta_stiff arrays 15..18: free with a dielectric)
    } else {
      if (t.leader()) band5Dev(Dv.band + size_t(T) * 5 * (2 * N + 1), 2 * N + 1, xs);
      t.barrier();
    }
    par::teamFor(t, N + 1, [&](int i) { b[i] = xs[2 * i]; });
    par::teamFor(t, N, [&](int i) { e[i] = xs[2 * i + 1]; });
    t.barrier();
    if (P.wNeu && t.leader()) e[P.wK] = ewD;
    t.barrier();
    trans(e, b, Rr, Lr, Rp, Lp, kEr, kEp);
    par::teamFor(t, N + 1, [&](int i) {
      J1r[of + i] = (i == 0 || i > P.wK) ? cplx() : Knr[i] + (2.0 * Dv.chiF1[i] / h) * kEr[i];
    });
    par::teamFor(t, N, [&](int i) { J1p[oc + i] = (i >= P.wK) ? cplx() : Knp[i] + (2.0 * Dv.chiC1[i] / h) * kEp[i]; });
    if (P.wNeu) {  // nothing inside the metal (FieldSolver::maskWall)
      t.barrier();
      par::teamFor(t, N + 1, [&](int i) {
        if (i > P.wK) { Rr[i] = cplx(); Lr[i] = cplx(); b[i] = cplx(); }
      });
      par::teamFor(t, N, [&](int i) {
        if (i >= P.wK) { Rp[i] = cplx(); Lp[i] = cplx(); }
        if (i > P.wK) e[i] = cplx();
      });
    }
    return;
  }
  // B_z
  par::teamFor(t, N + 1, [&](int i) { tf1[i] = 0.5 * (Pr[i] + Qr[i]); });
  par::teamFor(t, N, [&](int i) { tc1[i] = 0.5 * (Pp[i] + Qp[i]); });
  t.barrier();
  par::teamFor(t, N + 1, [&](int i) { rf[i] = 16.0 * b1[i] - 8.0 * h * (opCE(Er1, Ep1, i) + opCE(tf1, tc1, i)); });
  t.barrier();
  par::teamFor(t, N + 1, [&](int i) { b[i] = cplx(); });
  t.barrier();
  if (stiff && S.part) {
    stiffSolveTeam(true, rf, b);
  } else if (stiff) {
    if (t.leader()) stiffSolve(true, rf, b);
    t.barrier();
  } else {
    triSolveTeam(t, Tf[T], rf, b, dp, pu, pv);
  }
  // E_z
  par::teamFor(t, N + 1, [&](int i) { tf1[i] = 0.5 * (Pr[i] - Qr[i]); });
  par::teamFor(t, N, [&](int i) { tc1[i] = 0.5 * (Qp[i] - Pp[i]); });
  t.barrier();
  par::teamFor(t, N, [&](int i) {
    rc[i] = 16.0 * e1[i] + 8.0 * h * (opCB(Bp1, Br1, i) + opCB(tf1, tc1, i)) - 16.0 * h * jz1(i);
  });
  t.barrier();
  // sloped wall (FieldSolver::solveSlice): E_z = -slope E_r at the wall, E_r of level s^0 at face K
  const bool sloped = P.wNeu && P.wSlope != 0.0;
  const cplx ew = sloped ? -P.wSlope * 0.5 * (Rr0[P.wK] + fo.Lr[fo.f(m, n, P.wK)]) : cplx();
  if (sloped) {
    if (t.leader()) rc[P.wK - 1] += P.wA[T] * ew;
    t.barrier();
  }
  if (stiff && S.part) {
    stiffSolveTeam(false, rc, e);
  } else if (stiff) {
    if (t.leader()) stiffSolve(false, rc, e);
    t.barrier();
  } else {
    triSolveTeam(t, Tc[T], rc, e, dp, pu, pv);
  }
  if (P.wNeu) {
    t.barrier();
    if (t.leader()) e[P.wK] = ew;
    t.barrier();
  }
  // explicit transverse update (theta_stiff: R with Theta e, Theta b)
  const cplx *eR = e, *bR = b;
  double w1 = P.theta;
  if (stiff && S.part) {
    thetaApplyTeam(false, false, e, et);
    thetaApplyTeam(true, false, b, bt);
    eR = et; bR = bt; w1 = 1.0;
  } else if (stiff) {
    if (t.leader()) {
      thetaApply(false, false, e, et);
      thetaApply(true, false, b, bt);
    }
    t.barrier();
    eR = et; bR = bt; w1 = 1.0;
  }
  par::teamFor(t, N + 1, [&](int i) {
    if (i == 0) { Rr[0] = cplx(); Lr[0] = cplx(); return; }
    const cplx G = opG(e, i), Mf = opMf(b, i);
    Rr[i] = Pr[i] + w1 * D * (opG(eR, i) + opMf(bR, i));
    Lr[i] = Qr[i] - 0.25 * h * (G - Mf);
  });
  par::teamFor(t, N, [&](int i) {
    const cplx gg = opg(b, i), ie = (im / g.c[i]) * e[i];
    Rp[i] = Pp[i] + w1 * D * ((im / g.c[i]) * eR[i] - opg(bR, i));
    Lp[i] = Qp[i] - 0.25 * h * (ie + gg);
  });
  if (P.wNeu) {  // nothing inside the metal (FieldSolver::maskWall)
    t.barrier();
    par::teamFor(t, N + 1, [&](int i) {
      if (i > P.wK) { Rr[i] = cplx(); Lr[i] = cplx(); b[i] = cplx(); }
    });
    par::teamFor(t, N, [&](int i) {
      if (i >= P.wK) { Rp[i] = cplx(); Lp[i] = cplx(); }
      if (i > P.wK) e[i] = cplx();
    });
  }
}

// (1,2,1) filter of the beam current along zeta over the half-cells [k0, k1) (default: the stored range;
// Simulation::filterBeamCurrent), one thread per column of jr, jp, jz; zero beyond the ends of the range
inline void filterBeamDev(const CurrV& C, int passes, int k0 = -1, int k1 = -1) {
  if (passes <= 0) return;
  if (k0 < 0) { k0 = C.k0; k1 = C.k0 + C.nk; }
  const int M = C.M, N = C.N;
  for (int a = 0; a < 3; ++a) {
    cplx* v = (a == 0) ? C.jr : (a == 1) ? C.jp : C.jz;
    const int L = (a == 0) ? N + 1 : N;
    const CurrV c = C;
    par::forN(long(M + 1) * L, GEM_LAMBDA(long col) {
      const int m = int(col / L), i = int(col % L);
      auto at = [&](int k) -> cplx& { return v[(L == N + 1) ? c.f(m, k, i) : c.c(m, k, i)]; };
      for (int p = 0; p < passes; ++p) {
        cplx prev;
        for (int k = k0; k < k1; ++k) {
          cplx& x = at(k);
          const cplx cur = x;
          const cplx next = (k + 1 < k1) ? at(k + 1) : cplx();
          x = 0.25 * prev + 0.5 * cur + 0.25 * next;
          prev = cur;
        }
      }
    });
  }
}

// ---------------------------------------------------------------- storage
struct FieldStore {
  par::Array<cplx> Rr, Lr, Bz, Rp, Lp, Ez;
  void init(size_t nf, size_t nc) {
    for (auto* a : {&Rr, &Lr, &Bz}) a->clear(nf);
    for (auto* a : {&Rp, &Lp, &Ez}) a->clear(nc);
  }
  FieldsV view(int M, int Nz, int N, int n0, int ns) {
    return {M, Nz, N, Rr.data(), Lr.data(), Bz.data(), Rp.data(), Lp.data(), Ez.data(), n0, ns};
  }
};
struct CurrStore {
  par::Array<cplx> jr, jp, jz;
  par::Array<double> rho, rhoi;
  size_t nf = 0, nc = 0, nd = 0;
  void init(size_t nf_, size_t nc_, size_t nd_) {
    nf = nf_; nc = nc_; nd = nd_;
    jr.clear(nf); jp.clear(nc); jz.clear(nc); rho.clear(nd); rhoi.clear(nd);
  }
  void zero() {
    par::zero(jr.data(), nf); par::zero(jp.data(), nc); par::zero(jz.data(), nc);
    par::zero(rho.data(), nd); par::zero(rhoi.data(), nd);
  }
  CurrV view(int M, int Nz, int N, int k0, int nk) {
    return {M, Nz, N, jr.data(), jp.data(), jz.data(), rho.data(), rhoi.data(), k0, nk};
  }
};

}  // namespace dev

// ============================================================================
//  engine state and host-side control
// ============================================================================
// optional timing of the phases (environment variable GEMPIC_PROFILE=1);
// every timed phase ends with a device synchronization, which itself costs time
struct Profile {
  enum { BEAM, LOAD, PREP, COPY, PUSH, SOLVE, POST, CORR, END, DOWNLOAD, COUNT };
  bool on = false;
  double t[COUNT] = {};
  std::chrono::steady_clock::time_point last;
  void start() { if (on) { par::fence(); last = std::chrono::steady_clock::now(); } }
  void stop(int k) {
    if (!on) return;
    par::fence();
    const auto now = std::chrono::steady_clock::now();
    t[k] += std::chrono::duration<double>(now - last).count();
    last = now;
  }
  void report() const {
    if (!on) return;
    static const char* names[COUNT] = {"beam push+compaction", "fresh plasma (host)", "slice preparation",
                                       "backup/restore", "streaming push+deposit", "field solve",
                                       "trapped/freed", "R correction", "end of step", "download"};
    double tot = 0;
    for (double x : t) tot += x;
    std::printf("engine profile (s):");
    for (int k = 0; k < COUNT; ++k) std::printf("  %s %.3f", names[k], t[k]);
    std::printf("  total %.3f\n", tot);
  }
};

struct EngineState {
  Profile prof;
  // grid, ions, matrices
  par::Array<double> rho, c, Af, Ac, Vf, Vc, kC, kF;
  par::Array<dev::IonV> ions;
  par::Array<dev::AdkV> adk;
  par::Array<dev::LevelV> levels;
  par::Array<double> triData, partData;
  par::Array<double> wAd;  // FieldSolver::wA (metal wall)
  par::Array<dev::TriV> Tf, Tc;
  int triVersion = -1;  // FieldSolver::version() of the uploaded matrices
  par::Array<double> zz, zhs, zzc, zwlo, zwhi;  // longitudinal grid
  par::Array<int> cls;                          // matrix class of the slices
  par::Array<UndulatorV> und;                   // external fields
  par::Array<double> undK;                      // taper tables
  par::Array<MagnetV> mag;                      // transport elements
  par::Array<AnalyticPulseV> anl;               // analytic laser pulses
  // factorized matrices of the solver -> triData (same layout for every step)
  bool usePartition = false;  // numerics.tridiag (auto: on the GPU and in the GPU emulation)
  // number of chunks of the partition method for n rows (0: Thomas); depends on n only, so the result does
  // not depend on the team size; chunks of >= 8 rows
  static int partChunks(int n) { return n < 16 ? 0 : std::min(128, n / 8); }
  // partition data of one matrix (layout: r, fc, qa, qc [n each], cs [P], al, ga [L * 2P each], fbi [2P]);
  // Sc = double (TriV) or std::complex<double> (TriVC: the sub-diagonal a [n] comes first, written by the caller)
  template <class Sc>
  static void partitionDataT(int n, const std::vector<Sc>& a, const std::vector<Sc>& b, const std::vector<Sc>& c, int P,
                             std::vector<Sc>& out, int& L) {
    const int R = 2 * P;
    const Sc zero(0.0);
    std::vector<Sc> r(n, zero), fc(n, zero), qa(n, zero), qc(n, zero), cs(P, zero);
    std::vector<Sc> ra(R), rb(R), rc(R);
    for (int k = 0; k < P; ++k) {
      const int s = int((long)k * n / P), e = int((long)(k + 1) * n / P);
      Sc rr = 1.0 / b[s + 1];
      r[s + 1] = rr; qa[s + 1] = rr * a[s + 1]; fc[s + 1] = rr * c[s + 1];  // (blocks: rr on the left)
      for (int i = s + 2; i < e; ++i) {
        rr = 1.0 / (b[i] - a[i] * fc[i - 1]);
        r[i] = rr;
        qa[i] = -rr * a[i] * qa[i - 1];
        fc[i] = rr * (i == n - 1 ? zero : c[i]);
      }
      for (int i = s + 1; i < e; ++i) qc[i] = fc[i];
      for (int i = e - 3; i > s; --i) {
        const Sc cn = qc[i];
        qa[i] -= cn * qa[i + 1];
        qc[i] = -cn * qc[i + 1];
      }
      cs[k] = c[s];
      ra[2 * k] = (s == 0) ? zero : a[s];
      rb[2 * k] = b[s] - c[s] * qa[s + 1];
      rc[2 * k] = -c[s] * qc[s + 1];
      ra[2 * k + 1] = qa[e - 1];
      rb[2 * k + 1] = Sc(1.0);
      rc[2 * k + 1] = qc[e - 1];
    }
    std::vector<Sc> al, ga;
    L = 0;
    for (int st = 1; st < R; st *= 2, ++L) {
      std::vector<Sc> na(R), nb(R), nc(R);
      for (int i = 0; i < R; ++i) {
        const bool lo = i - st >= 0, hi = i + st < R;
        const Sc alpha = lo ? Sc(-ra[i] / rb[i - st]) : zero, gamma = hi ? Sc(-rc[i] / rb[i + st]) : zero;
        al.push_back(alpha);
        ga.push_back(gamma);
        na[i] = lo ? Sc(alpha * ra[i - st]) : zero;
        nc[i] = hi ? Sc(gamma * rc[i + st]) : zero;
        nb[i] = rb[i] + (lo ? Sc(alpha * rc[i - st]) : zero) + (hi ? Sc(gamma * ra[i + st]) : zero);
      }
      ra.swap(na); rb.swap(nb); rc.swap(nc);
    }
    for (auto* v : {&r, &fc, &qa, &qc, &cs}) out.insert(out.end(), v->begin(), v->end());
    out.insert(out.end(), al.begin(), al.end());
    out.insert(out.end(), ga.begin(), ga.end());
    for (int i = 0; i < R; ++i) out.push_back(1.0 / rb[i]);
  }
  static void partitionData(const Tridiag& T, int P, std::vector<double>& out, int& L) {
    partitionDataT<double>(T.n, T.a, T.b, T.cc, P, out, L);
  }
  // 2x2 complex block (row-major) for the block partition data of pentadiagonal systems
  struct HM2 {
    cd a, b, c, d;
    HM2() : a(0.0), b(0.0), c(0.0), d(0.0) {}
    explicit HM2(double s) : a(s), b(0.0), c(0.0), d(s) {}  // s times the identity
    HM2(cd a_, cd b_, cd c_, cd d_) : a(a_), b(b_), c(c_), d(d_) {}
    HM2 operator+(const HM2& q) const { return {a + q.a, b + q.b, c + q.c, d + q.d}; }
    HM2 operator-(const HM2& q) const { return {a - q.a, b - q.b, c - q.c, d - q.d}; }
    HM2 operator-() const { return {-a, -b, -c, -d}; }
    HM2 operator*(const HM2& q) const {
      return {a * q.a + b * q.c, a * q.b + b * q.d, c * q.a + d * q.c, c * q.b + d * q.d};
    }
    HM2& operator-=(const HM2& q) { return *this = *this - q; }
    HM2 inv() const {
      const cd det = a * d - b * c;
      return {d / det, -b / det, -c / det, a / det};
    }
    friend HM2 operator/(double s, const HM2& q) {
      const HM2 r = q.inv();
      return {s * r.a, s * r.b, s * r.c, s * r.d};
    }
    friend HM2 operator/(const HM2& p, const HM2& q) { return p * q.inv(); }
  };
  // block partition data (layout: a [nb], then as partitionData) of a pentadiagonal matrix of n rows, given by its
  // Banded5 LU factors (5 n entries: L at offsets -2, -1, 1/U(i,i), U at +1, +2): the matrix is rebuilt as L U,
  // padded with an identity row to 2 nb rows and split into 2x2 blocks. Returns false if nb is too small.
  static bool blockPartition(const std::complex<double>* LU, int n, std::vector<HM2>& out, int& nb, int& P, int& L) {
    auto at = [&](int i, int k) { return LU[size_t(i) * 5 + size_t(k + 2)]; };
    nb = (n + 1) / 2;
    P = partChunks(nb);
    if (P == 0) return false;
    auto A = [&](int i, int j) -> cd {  // entry of L U, identity beyond row n-1
      if (i >= n || j >= n) return (i == j) ? cd(1.0) : cd(0.0);
      if (j < 0 || j < i - 2 || j > i + 2) return cd(0.0);
      cd s(0.0);
      for (int q = std::max(std::max(i, j) - 2, 0); q <= std::min(i, j); ++q) {
        const cd l = (q == i) ? cd(1.0) : at(i, q - i);
        const cd u = (q == j) ? 1.0 / at(q, 0) : at(q, j - q);
        s += l * u;
      }
      return s;
    };
    std::vector<HM2> a(nb), b(nb), c(nb);
    for (int I = 0; I < nb; ++I)
      for (int dJ = -1; dJ <= 1; ++dJ) {
        const int J = I + dJ;
        if (J < 0 || J >= nb) continue;
        const HM2 m(A(2 * I, 2 * J), A(2 * I, 2 * J + 1), A(2 * I + 1, 2 * J), A(2 * I + 1, 2 * J + 1));
        (dJ < 0 ? a : dJ == 0 ? b : c)[I] = m;
      }
    out.insert(out.end(), a.begin(), a.end());
    partitionDataT<HM2>(nb, a, b, c, P, out, L);
    return true;
  }
  // device views of block partition data (hd: all matrices, lay: nb, P, L, offset per matrix)
  static std::vector<dev::BlkV> blockViews(const dev::M2* base, const std::vector<std::array<size_t, 4>>& lay) {
    std::vector<dev::BlkV> v;
    for (const auto& y : lay) {
      const int n = int(y[0]), P = int(y[1]), L = int(y[2]), R = 2 * P;
      const dev::M2* p = base + y[3];
      dev::BlkV b{0, n, P, L, p, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
      p += n;
      b.r = p; b.fc = p + n; b.qa = p + 2 * size_t(n); b.qc = p + 3 * size_t(n); b.cs = p + 4 * size_t(n);
      b.al = b.cs + P; b.ga = b.al + size_t(L) * R; b.fbi = b.ga + size_t(L) * R;
      v.push_back(b);
    }
    return v;
  }
  // build the block partition data of the Banded5 factor sets (each 5 n entries) into store / views
  bool uploadBlocks(const std::vector<const std::complex<double>*>& LUs, int n, par::Array<dev::M2>& store,
                    par::Array<dev::BlkV>& views) {
    std::vector<HM2> hd;
    std::vector<std::array<size_t, 4>> lay;
    for (const auto* LU : LUs) {
      const size_t off = hd.size();
      int nb = 0, P = 0, L = 0;
      if (!blockPartition(LU, n, hd, nb, P, L)) return false;
      lay.push_back({size_t(nb), size_t(P), size_t(L), off});
    }
    std::vector<dev::M2> dv(hd.size());
    for (size_t i = 0; i < hd.size(); ++i)
      dv[i] = dev::M2{cplx(hd[i].a.real(), hd[i].a.imag()), cplx(hd[i].b.real(), hd[i].b.imag()),
                      cplx(hd[i].c.real(), hd[i].c.imag()), cplx(hd[i].d.real(), hd[i].d.imag())};
    store.assign(dv.data(), dv.size());
    const std::vector<dev::BlkV> v = blockViews(store.data(), lay);
    views.assign(v.data(), v.size());
    return true;
  }
  void uploadMatrices(const FieldSolver& fs, int M) {
    std::vector<double> td, pd;
    const int nT = fs.classes() * (M + 1);
    std::vector<int> Ls;
    for (int t = 0; t < nT; ++t)
      for (const Tridiag* T : {&fs.Tf[t], &fs.Tc[t]}) {
        td.insert(td.end(), T->a.begin(), T->a.end());
        td.insert(td.end(), T->cp.begin(), T->cp.end());
        td.insert(td.end(), T->den.begin(), T->den.end());
        const int P = usePartition ? partChunks(T->n) : 0;
        int L = 0;
        if (P > 0) partitionData(*T, P, pd, L);
        Ls.push_back(L);
      }
    if (triVersion < 0) {  // first call: allocate and build the views
      triData.assign(td.data(), td.size());
      if (!pd.empty()) partData.assign(pd.data(), pd.size());
      std::vector<dev::TriV> tf, tc;
      size_t off = 0, poff = 0;
      int j = 0;
      for (int t = 0; t < nT; ++t)
        for (int which = 0; which < 2; ++which, ++j) {
          const Tridiag& T = which ? fs.Tc[t] : fs.Tf[t];
          const double* base = triData.data() + off;
          dev::TriV v{T.i0, T.n, base, base + T.n, base + 2 * size_t(T.n), 0, 0,
                      nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
          const int P = usePartition ? partChunks(T.n) : 0;
          if (P > 0) {
            const int n = T.n, R = 2 * P, L = Ls[j];
            const double* p = partData.data() + poff;
            v.P = P; v.L = L;
            v.r = p; v.fc = p + n; v.qa = p + 2 * size_t(n); v.qc = p + 3 * size_t(n); v.cs = p + 4 * size_t(n);
            v.al = v.cs + P; v.ga = v.al + size_t(L) * R; v.fbi = v.ga + size_t(L) * R;
            poff += 4 * size_t(n) + P + 2 * size_t(L) * R + R;
          }
          (which ? tc : tf).push_back(v);
          off += 3 * size_t(T.n);
        }
      Tf.assign(tf.data(), tf.size());
      Tc.assign(tc.data(), tc.size());
    } else {
      par::upload(triData.data(), td.data(), td.size());
      if (!pd.empty()) par::upload(partData.data(), pd.data(), pd.size());
    }
    triVersion = fs.version();
    // metal wall of the level (FieldSolver::setWall)
    wAd.assign(fs.wA.data(), fs.wA.size());
    P.wK = fs.wK; P.wNeu = fs.wNeu ? 1 : 0;
    P.wR = fs.wR; P.wAf = fs.wAf; P.wSlope = fs.wSlope;
    P.wA = wAd.data();
    // numerics.theta_stiff: a, the pentadiagonal LU factors, the factors of S and the Laplacians (StiffV)
    P.stiff = dev::StiffV{0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                          nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, 0, nullptr, nullptr};
    if (fs.stiff()) {
      const int N = fs.N;
      std::vector<double> av(nT), s(size_t(nT) * N * 6, 0.0), l(size_t(M + 1) * N * 6, 0.0);
      std::vector<cplx> bc(size_t(nT) * 5 * N), bf(size_t(nT) * 5 * N);
      for (int t = 0; t < nT; ++t) {
        const FieldSolver::Stiff& S = fs.St[t];
        av[t] = S.a;
        for (int k = 0; k < 2; ++k) {
          const Tridiag& T = k ? S.Sf : S.Sc;
          double* o = s.data() + (size_t(3 * k) * nT + t) * N;  // blocks: sca, sccp, scden, sfa, sfcp, sfden
          for (int r = 0; r < T.n; ++r) {
            o[r] = T.a[r];
            o[size_t(nT) * N + r] = T.cp[r];
            o[2 * size_t(nT) * N + r] = T.den[r];
          }
          const Banded5& B = k ? S.Bf : S.Bc;
          cplx* bo = (k ? bf.data() : bc.data()) + size_t(t) * 5 * N;
          for (size_t j = 0; j < B.A.size(); ++j) bo[j] = cplx(B.A[j].real(), B.A[j].imag());
        }
      }
      for (int m = 0; m <= M; ++m)
        for (int k = 0; k < 2; ++k) {
          const Tridiag& L = k ? fs.Lf[m] : fs.Lc[m];
          double* o = l.data() + (size_t(3 * k) * (M + 1) + m) * N;  // blocks: lca, lcb, lcc, lfa, lfb, lfc
          for (int r = 0; r < L.n; ++r) {
            o[r] = L.a[r];
            o[size_t(M + 1) * N + r] = L.b[r];
            o[2 * size_t(M + 1) * N + r] = L.cc[r];
          }
        }
      stiffA.assign(av.data(), av.size());
      stiffS.assign(s.data(), s.size());
      stiffL.assign(l.data(), l.size());
      stiffBc.assign(bc.data(), bc.size());
      stiffBf.assign(bf.data(), bf.size());
      const double* sp = stiffS.data();
      const double* lp = stiffL.data();
      const size_t ts = size_t(nT) * N, ls = size_t(M + 1) * N;
      P.stiff = dev::StiffV{1, stiffA.data(), stiffBc.data(), stiffBf.data(), sp, sp + ts, sp + 2 * ts, sp + 3 * ts,
                            sp + 4 * ts, sp + 5 * ts, lp, lp + ls, lp + 2 * ls, lp + 3 * ls, lp + 4 * ls, lp + 5 * ls,
                            0, nullptr, nullptr};
      if (usePartition && partChunks(N - 1) > 0) uploadStiffPartition(fs, M);
    }
  }
  // numerics.theta_stiff with the partition method (StiffV::part): per class and mode T and k = 0 (centres),
  // 1 (faces) the matrix S = 1 - a Lap (real) and the two factors of the implicit matrix
  // 16 - al1 Lap + al2 Lap^2 = al2 (Lap - lambda_+) (Lap - lambda_-), lambda_+- the roots of al2 x^2 - al1 x + 16
  // (complex when al1^2 < 64 al2, e.g. for theta_stiff between ~0.02 and ~0.7 with theta = 0.5). Both factors are
  // strictly diagonally dominant (Lap: weakly dominant with a non-positive diagonal; Re lambda_+- > 0), so the
  // partition method needs no pivoting.
  void uploadStiffPartition(const FieldSolver& fs, int M) {
    const int nT = fs.classes() * (M + 1);
    struct Lay {
      int i0, n, P, L;
      size_t off;
    };
    std::vector<double> sd;
    std::vector<cd> fd;
    std::vector<Lay> ls, lf;
    for (int t = 0; t < nT; ++t) {
      const FieldSolver::Stiff& S = fs.St[t];
      const int m = t % (M + 1);
      const cd sq = std::sqrt(cd(S.al1 * S.al1 - 64.0 * S.al2, 0.0));
      const cd q = 0.5 * (S.al1 + sq);  // |q| >= al1 / 2: lambda_+ = q / al2, lambda_- = 16 / q without cancellation
      const cd lp = q / S.al2, lm = 16.0 / q;
      for (int k = 0; k < 2; ++k) {
        const Tridiag& Sm = k ? S.Sf : S.Sc;
        Lay y{Sm.i0, Sm.n, partChunks(Sm.n), 0, sd.size()};
        sd.insert(sd.end(), Sm.a.begin(), Sm.a.end());
        partitionData(Sm, y.P, sd, y.L);
        ls.push_back(y);
        const Tridiag& Lap = k ? fs.Lf[m] : fs.Lc[m];
        const int n = Lap.n;
        for (int j = 0; j < 2; ++j) {
          const cd shift = j ? lm : lp, sc = j ? cd(1.0) : cd(S.al2);
          std::vector<cd> a(n), b(n), c(n);
          for (int r = 0; r < n; ++r) {
            a[r] = sc * Lap.a[r];
            b[r] = sc * (Lap.b[r] - shift);
            c[r] = sc * Lap.cc[r];
          }
          Lay z{Lap.i0, n, partChunks(n), 0, fd.size()};
          fd.insert(fd.end(), a.begin(), a.end());
          partitionDataT<cd>(n, a, b, c, z.P, fd, z.L);
          lf.push_back(z);
        }
      }
    }
    std::vector<cplx> fc(fd.size());
    for (size_t i = 0; i < fd.size(); ++i) fc[i] = cplx(fd[i].real(), fd[i].imag());
    stiffPd.assign(sd.data(), sd.size());
    stiffPc.assign(fc.data(), fc.size());
    std::vector<dev::TriV> tv;
    for (const Lay& y : ls) {
      const double* p = stiffPd.data() + y.off;
      const int n = y.n, R = 2 * y.P;
      dev::TriV v{y.i0, n, p, nullptr, nullptr, y.P, y.L, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                  nullptr};
      p += n;
      v.r = p; v.fc = p + n; v.qa = p + 2 * size_t(n); v.qc = p + 3 * size_t(n); v.cs = p + 4 * size_t(n);
      v.al = v.cs + y.P; v.ga = v.al + size_t(y.L) * R; v.fbi = v.ga + size_t(y.L) * R;
      tv.push_back(v);
    }
    std::vector<dev::TriVC> fv;
    for (const Lay& y : lf) {
      const cplx* p = stiffPc.data() + y.off;
      const int n = y.n, R = 2 * y.P;
      dev::TriVC v{y.i0, n, y.P, y.L, p, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
      p += n;
      v.r = p; v.fc = p + n; v.qa = p + 2 * size_t(n); v.qc = p + 3 * size_t(n); v.cs = p + 4 * size_t(n);
      v.al = v.cs + y.P; v.ga = v.al + size_t(y.L) * R; v.fbi = v.ga + size_t(y.L) * R;
      fv.push_back(v);
    }
    stiffTri.assign(tv.data(), tv.size());
    stiffFac.assign(fv.data(), fv.size());
    P.stiff.part = 1;
    P.stiff.sT = stiffTri.data();
    P.stiff.fT = stiffFac.data();
  }
  par::Array<double> stiffPd;
  par::Array<cplx> stiffPc;
  par::Array<dev::TriV> stiffTri;
  par::Array<dev::TriVC> stiffFac;
  par::Array<double> stiffA, stiffS, stiffL;
  par::Array<cplx> stiffBc, stiffBf;
  // dielectric (FieldSolver::setDielectric): chi of both levels every step, the band matrices when they change,
  // the running polarization currents (allocated once)
  // bound electrons (BoundMedium): device copies of the medium and its scratch
  par::Array<double> bCS, bSN, bNa0, bNa1, bEx0, bEx1, bJr0, bJr1, bJx, bHx;
  par::Array<BlochNode> bSt0, bSt1;
  par::Array<cplx> bModes;  // J0r, J1r, Hr, sJ1r, sHr (faces), J0p, J1p, Hp, sJ1p, sHp (centres), jrc
  par::Array<dev::LevelV> bLev;
  void uploadBound(const BoundMedium& b, int M, int N) {
    if (!b.on) { P.bound.on = 0; return; }
    const size_t nn = b.st0.size(), nf = size_t(M + 1) * (N + 1), nc = size_t(M + 1) * N;
    if (bSt0.capacity() != nn) {  // first call: allocate, constant tables
      bCS.assign(b.cs.data(), b.cs.size());
      bSN.assign(b.sn.data(), b.sn.size());
      bNa0.clear(size_t(N)); bNa1.clear(size_t(N));
      bSt0.clear(nn); bSt1.clear(nn);
      for (auto* a : {&bEx0, &bEx1, &bJr0, &bJr1, &bJx, &bHx}) a->clear(nn);
      bModes.clear(5 * nf + 6 * nc);
      std::vector<dev::LevelV> lv;
      for (int k = 0; k < 3; ++k)
        for (const auto& L : b.adkL[k].lev) lv.push_back({L.logpre, L.power, L.expo, L.Epeak, L.Emin});
      if (!lv.empty()) bLev.assign(lv.data(), lv.size());
    }
    par::upload(bNa0.data(), b.na0.data(), size_t(N));
    par::upload(bNa1.data(), b.na1.data(), size_t(N));
    par::upload(bSt0.data(), b.st0.data(), nn);
    par::upload(bSt1.data(), b.st1.data(), nn);
    par::upload(bEx0.data(), b.Ex0.data(), nn);
    par::upload(bEx1.data(), b.Ex1.data(), nn);
    par::upload(bJr0.data(), b.Jr0.data(), nn);
    par::upload(bJr1.data(), b.Jr1.data(), nn);
    dev::BoundV& B = P.bound;
    B.on = 1; B.nphi = b.nphi; B.nc = b.nc; B.ion = b.ion ? 1 : 0; B.sp = sim_bound_sp;
    B.L = b.L;
    B.cs = bCS.data(); B.sn = bSN.data(); B.na0 = bNa0.data(); B.na1 = bNa1.data();
    B.st0 = bSt0.data(); B.st1 = bSt1.data();
    B.Ex0 = bEx0.data(); B.Ex1 = bEx1.data(); B.Jr0 = bJr0.data(); B.Jr1 = bJr1.data();
    B.Jx = bJx.data(); B.Hx = bHx.data();
    cplx* q = bModes.data();
    B.J0r = q; B.J1r = q + nf; B.Hr = q + 2 * nf; B.sJ1r = q + 3 * nf; B.sHr = q + 4 * nf;
    cplx* c = q + 5 * nf;
    B.J0p = c; B.J1p = c + nc; B.Hp = c + 2 * nc; B.sJ1p = c + 3 * nc; B.sHp = c + 4 * nc; B.jrc = c + 5 * nc;
    for (int k = 0; k < 3; ++k) {
      const AdkRates& R = b.adkL[k];
      B.adk[k] = dev::AdkV{R.Z0, R.Zmax, R.Emin_all, bLev.capacity() > 0 ? bLev.data() + k : nullptr};
    }
  }
  void downloadBound(BoundMedium& b) {
    const size_t nn = b.st0.size();
    par::download(b.st0.data(), bSt0.data(), nn);
    par::download(b.st1.data(), bSt1.data(), nn);
    par::download(b.Ex0.data(), bEx0.data(), nn);
    par::download(b.Ex1.data(), bEx1.data(), nn);
    par::download(b.Jr0.data(), bJr0.data(), nn);
    par::download(b.Jr1.data(), bJr1.data(), nn);
  }
  int sim_bound_sp = -1;
  par::Array<double> dielChi;
  par::Array<cplx> dielBand, dielJ;
  int dielVersion = -1;
  void uploadDiel(const FieldSolver& fs, int M) {
    if (!fs.dielectric()) { P.diel = dev::DielV{0, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
                                                nullptr, nullptr, 0, nullptr}; return; }
    const int N = fs.N;
    std::vector<double> chi;
    for (const auto* v : {&fs.dChiC1, &fs.dChiF1, &fs.dChiC0, &fs.dChiF0}) chi.insert(chi.end(), v->begin(), v->end());
    if (dielChi.capacity() != chi.size()) dielChi.assign(chi.data(), chi.size());
    else par::upload(dielChi.data(), chi.data(), chi.size());
    if (fs.version() != dielVersion) {
      std::vector<cplx> band;
      for (const Banded5& B : fs.Bd)
        for (const cd& a : B.A) band.push_back(cplx(a.real(), a.imag()));
      if (dielBand.capacity() != band.size()) dielBand.assign(band.data(), band.size());
      else par::upload(dielBand.data(), band.data(), band.size());
      dielPart = false;  // numerics.tridiag = partition: block partition data of the slice matrices
      if (usePartition) {
        std::vector<const std::complex<double>*> lus;
        for (const Banded5& B : fs.Bd) lus.push_back(B.A.data());
        dielPart = uploadBlocks(lus, 2 * N + 1, dielBlk, dielBlkV);
      }
      dielVersion = fs.version();
    }
    const size_t npf = size_t(M + 1) * (N + 1), npc = size_t(M + 1) * N;
    if (dielJ.capacity() != 4 * (npf + npc)) dielJ.clear(4 * (npf + npc));
    const double* c = dielChi.data();
    cplx* J = dielJ.data();
    P.diel = dev::DielV{1, c, c + N, c + 2 * N + 1, c + 3 * N + 1, dielBand.data(),
                        J, J + 2 * npf, J + 2 * npf + 2 * npc, J + 4 * npf + 2 * npc, dielPart ? 1 : 0,
                        dielPart ? dielBlkV.data() : nullptr};
  }
  // numerics.tridiag = partition: partition data of a source filter (vector filter as 2x2 blocks, scalar filter as
  // TriV), per mode; sets fv.part when every mode has enough rows
  struct FiltPart {
    par::Array<dev::M2> blk;
    par::Array<dev::BlkV> bv;
    par::Array<double> sd;
    par::Array<dev::TriV> tv;
  };
  FiltPart filtPart, bfiltPart;
  void filterPartition(const SourceFilter& sf, int M, int N, dev::FiltV& fv, FiltPart& fp) {
    std::vector<const std::complex<double>*> lus;
    for (const Banded5& B : sf.vectorFactors()) lus.push_back(B.A.data());
    if (partChunks(N) == 0 || !uploadBlocks(lus, 2 * N + 1, fp.blk, fp.bv)) return;
    std::vector<double> sd;
    std::vector<std::array<int, 3>> lay;  // P, L, offset
    for (int m = 0; m <= M; ++m) {
      Tridiag T;
      T.i0 = 0; T.n = N;
      T.a = sf.scalarMatrix(0)[m]; T.b = sf.scalarMatrix(1)[m]; T.cc = sf.scalarMatrix(2)[m];
      const int off = int(sd.size()), P = partChunks(N);
      int L = 0;
      sd.insert(sd.end(), T.a.begin(), T.a.end());
      partitionData(T, P, sd, L);
      lay.push_back({P, L, off});
    }
    fp.sd.assign(sd.data(), sd.size());
    std::vector<dev::TriV> tv;
    for (const auto& y : lay) {
      const int P = y[0], L = y[1], R = 2 * P, n = N;
      const double* p = fp.sd.data() + y[2];
      dev::TriV v{0, n, p, nullptr, nullptr, P, L, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr};
      p += n;
      v.r = p; v.fc = p + n; v.qa = p + 2 * size_t(n); v.qc = p + 3 * size_t(n); v.cs = p + 4 * size_t(n);
      v.al = v.cs + P; v.ga = v.al + size_t(L) * R; v.fbi = v.ga + size_t(L) * R;
      tv.push_back(v);
    }
    fp.tv.assign(tv.data(), tv.size());
    fv.part = 1;
    fv.vb = fp.bv.data();
    fv.sv = fp.tv.data();
  }
  bool dielPart = false;
  par::Array<dev::M2> dielBlk;
  par::Array<dev::BlkV> dielBlkV;
  dev::Params P{};
  // fields and currents: index 0/1 swap every step
  dev::FieldStore F[2];
  dev::CurrStore Cb[2], Cs[2];
  int iold = 0;  // F[iold] = level s^0 (fold), Cb[iold] = c0b, Cs[iold] = c0s
  par::Array<cplx> pred[2], predP[2];  // predicted j^1 (index ip = current slice)
  int ip = 0;
  par::Array<cplx> solveScratch;
  // plasma.smooth_length
  par::Array<cplx> filtBand, filtScratch;
  par::Array<double> filtS;
  dev::FiltV filt{0, 0, nullptr, nullptr, nullptr, nullptr, 0, nullptr, nullptr};
  // numerics.beam_smooth_length (radial smoothing of the beam current)
  par::Array<cplx> bfiltBand, bfiltScratch;
  par::Array<double> bfiltS;
  dev::FiltV bfilt{0, 0, nullptr, nullptr, nullptr, nullptr, 0, nullptr, nullptr};
  std::vector<dev::CurrStore> local;  // CPU: per-thread currents of one half-cell
  // particles
  par::Array<Particle> stream, backup, born, beam, beamTmp, pnext, pprev;
  par::Array<Particle> trapList;  // MPI block: particles trapped during the march (C_TRAP)
  par::Array<cplx> preAbs;        // MPI block: absorber layer before the absorber, per stored slice (preW each)
  std::vector<char> preHave;
  size_t preW = 0;
  int preF = 0, preC = 0;  // first kept face / centre
  par::Array<int> preIdx;  // slices of swapPreAbsorber
  par::Array<cplx> belowR, belowP;  // MPI block: prediction at slice a
  par::Array<cplx> frontDR, frontDP;  // MPI block: the front rank's j^1 - j^0 (streaming) at half-cell b
  dev::CurrStore aux[3];            // MPI block: halo deposits H, the front rank's raw current Rw, scratch
  bool auxReady = false;
  par::Array<Particle> plist;       // MPI block: particles of pushBeams / depositBeams
  par::Array<int> pflag;
  // numerics.beam_consistent: radial flux of the step (jz: the change of the deposit, jr: the flux), the first-push
  // states of the last step (start of the next flux with beam_field = mean; nCc of them, 0: none)
  dev::CurrStore Fl;
  par::Array<Particle> ccStart;
  int nCc = 0;
  dev::CurrV flview() { return Fl.view(P.M, P.Nz, P.N, ck0, cnk); }
  par::Array<Particle> beamSave;  // beam_field = mean: the beam list at s^0
  par::Array<int> beamMap;        // beam_field = mean: index of beamSave[i] in the beam list after the push, or -1
  par::Array<unsigned long long> lcntScratch;
  par::Array<int> cnt;
  par::Array<unsigned long long> lcnt;
  par::Array<double> bound, freed, exitSt;
  par::Array<cplx> ffGf, ffGc;  // flying focus: incident field G(r, zeta) (Simulation::ffGf, ffGc)
  par::Array<cplx> incF, incC;  // file lasers with inject = boundary: layer field of the level (Simulation::incF, incC)
  size_t nf = 0, nc = 0, nd = 0;
  int fn0 = 0, fns = 0;  // stored slices [fn0, fn0 + fns) (Simulation::fold)
  int ck0 = 0, cnk = 0;  // stored half-cells [ck0, ck0 + cnk) (Simulation::c0b)
  dev::FieldsV fview(int k) { return F[k].view(P.M, P.Nz, P.N, fn0, fns); }
  dev::CurrV bview(int k) { return Cb[k].view(P.M, P.Nz, P.N, ck0, cnk); }
  dev::CurrV sview(int k) { return Cs[k].view(P.M, P.Nz, P.N, ck0, cnk); }
  int zStride = 1, maxSpan = 0;
  // host copies of the counters
  int nBeam = 0, nPprev = 0;
  std::vector<int> hcnt = std::vector<int>(dev::C_COUNT, 0);

  void pushCounters() { par::upload(cnt.data(), hcnt.data(), hcnt.size()); }
  void pullCounters() {
    par::fence();
    par::download(hcnt.data(), cnt.data(), hcnt.size());
    if (hcnt[dev::C_OVERFLOW]) throw std::runtime_error("parallel engine: particle buffer overflow (internal error)");
  }
};

// the zeta march (Engine::march): slices nHi ... nLo
struct Engine::MarchSpec {
  int nHi, nLo;
  double s1;
  long streamCap, bornCap;
  const BlockMarch* bm;        // MPI block (null: the whole window)
  const cplx *belowR, *belowP;  // MPI block with a rank behind: prediction at slice nLo
  const cplx *frontDR = nullptr, *frontDP = nullptr;  // MPI block with a rank in front: its j^1 - j^0 at nHi + 1
};
bool Engine::gpuBuild() {
#if defined(GEM_BACKEND_CUDA)
  return true;
#else
  return false;
#endif
}

std::string Engine::describe() { return par::describe(); }

Engine::~Engine() { st->prof.report(); }

Engine::Engine(Simulation& s) : sim(s), st((par::initDevice(), new EngineState)) {
  EngineState& E = *st;
  if (const char* e = std::getenv("GEMPIC_PROFILE")) E.prof.on = (e[0] == '1');
  const RadialGrid& g = sim.g;
  const int M = sim.M, Nz = sim.Nz, N = g.N;
  // storage as on the host: the whole window, or the block of an MPI rank with its ghosts
  E.fn0 = sim.fold.n0;
  E.fns = sim.fold.ns;
  E.ck0 = sim.c0b.k0;
  E.cnk = sim.c0b.nk;
  E.nf = size_t(M + 1) * E.fns * (N + 1);
  E.nc = size_t(M + 1) * E.fns * N;
  // grid
  E.rho.assign(g.rho.data(), g.rho.size());
  E.c.assign(g.c.data(), g.c.size());
  E.Af.assign(g.Af.data(), g.Af.size());
  E.Ac.assign(g.Ac.data(), g.Ac.size());
  E.Vf.assign(g.Vf.data(), g.Vf.size());
  E.Vc.assign(g.Vc.data(), g.Vc.size());
  E.kC.assign(g.kC.data(), g.kC.size());
  E.kF.assign(g.kF.data(), g.kF.size());
  // ions and ADK tables
  const auto& ionsCfg = sim.cfg.ions;
  std::vector<dev::IonV> iv;
  std::vector<dev::LevelV> lv;
  std::vector<size_t> levOff;
  for (size_t s = 0; s < ionsCfg.size(); ++s) {
    const auto& I = ionsCfg[s];
    iv.push_back({I.mobile ? 1 : 0, I.ionization ? 1 : 0, I.Zmax, I.mass});
    levOff.push_back(lv.size());
    const AdkRates& R = sim.adk[s];
    for (const auto& L : R.lev) lv.push_back({L.logpre, L.power, L.expo, L.Epeak, L.Emin});
    E.zStride = std::max(E.zStride, int(sim.exitStates[s].size()));
    if (I.ionization) E.maxSpan = std::max(E.maxSpan, I.Zmax);
  }
  E.levels.assign(lv.data(), lv.size());
  std::vector<dev::AdkV> av;
  for (size_t s = 0; s < ionsCfg.size(); ++s) {
    const AdkRates& R = sim.adk[s];
    av.push_back({R.Z0, R.Zmax, R.Emin_all, E.levels.data() + levOff[s]});
  }
  E.ions.assign(iv.data(), iv.size());
  E.adk.assign(av.data(), av.size());
  // tridiagonal matrices (factorized on the host, per matrix class and mode)
  {
    const auto td = sim.cfg.numerics.tridiag;
#if defined(GEM_BACKEND_CUDA) || defined(GEM_EMULATE_GPU)
    const bool gpuPaths = true;
#else
    const bool gpuPaths = false;
#endif
    E.usePartition = td == NumericsConfig::Tridiag::Partition || (td == NumericsConfig::Tridiag::Auto && gpuPaths);
  }
  E.uploadMatrices(sim.solver, M);
  {
    const ZetaGrid& zg = sim.zg;
    E.zz.assign(zg.z.data(), zg.z.size());
    E.zhs.assign(zg.hs.data(), zg.hs.size());
    E.zzc.assign(zg.zc.data(), zg.zc.size());
    E.zwlo.assign(zg.wlo.data(), zg.wlo.size());
    E.zwhi.assign(zg.whi.data(), zg.whi.size());
    std::vector<int> cl(Nz);
    for (int n = 0; n < Nz; ++n) cl[n] = sim.solver.classOf(n);
    E.cls.assign(cl.data(), cl.size());
  }
  // parameters
  dev::Params& P = E.P;
  P.M = M; P.Nz = Nz; P.N = N; P.Delta = sim.Delta;
  P.rWall = sim.rWall;
  P.trapExtra = (sim.cfg.numerics.trap_advance - 1.0) * sim.Delta;
  P.trapGamma = sim.cfg.numerics.trap_gamma;
  P.trapGammaIon = sim.cfg.numerics.trap_gamma_ion;
  P.trapQmax = sim.trapMaxCharge();
  P.trapNmax = sim.cfg.numerics.trap_split_max;
  P.src = sim.src;
  P.theta = sim.cfg.numerics.theta;
  P.zv = ZetaView{Nz, sim.zg.uniform ? 1 : 0, sim.zg.h, E.zz.data(), E.zhs.data(), E.zzc.data(), E.zwlo.data(),
                  E.zwhi.data()};
  P.cls = E.cls.data();
  P.vay = sim.cfg.numerics.beam_vay ? 1 : 0;
  P.rad = sim.rad;
  P.beamDzMax = sim.cfg.numerics.beam_dz_max;
  if (!sim.undV.empty()) E.und.assign(sim.undV.data(), sim.undV.size());
  if (!sim.undK.empty()) E.undK.assign(sim.undK.data(), sim.undK.size());
  if (!sim.magV.empty()) E.mag.assign(sim.magV.data(), sim.magV.size());
  P.ext = ExternalV{int(sim.undV.size()), sim.undV.empty() ? nullptr : E.und.data(),
                    sim.undK.empty() ? nullptr : E.undK.data(), int(sim.magV.size()),
                    sim.magV.empty() ? nullptr : E.mag.data()};
  if (!sim.anV.empty()) E.anl.assign(sim.anV.data(), sim.anV.size());
  P.an = AnalyticV{int(sim.anV.size()), sim.anV.empty() ? nullptr : E.anl.data(), sim.an.spp};
  P.g = {N, E.rho.data(), E.c.data(), E.Af.data(), E.Ac.data(), E.Vf.data(), E.Vc.data(), E.kC.data(), E.kF.data()};
  P.nIons = int(ionsCfg.size());
  P.ions = E.ions.data();
  P.adk = E.adk.data();
  P.vz_min = sim.cfg.numerics.vz_min;
  P.vz_beam = sim.cfg.numerics.vz_beam;
  P.seed = sim.cfg.numerics.seed;
  // fields: fold from the host (lasers, bunch fields), fnew = 0
  for (auto& F : E.F) F.init(E.nf, E.nc);
  auto up = [](par::Array<cplx>& d, const std::vector<cd>& h) {
    par::upload(d.data(), reinterpret_cast<const cplx*>(h.data()), h.size());
  };
  dev::FieldStore& Fo = E.F[E.iold];
  up(Fo.Rr, sim.fold.Rr); up(Fo.Lr, sim.fold.Lr); up(Fo.Bz, sim.fold.Bz);
  up(Fo.Rp, sim.fold.Rp); up(Fo.Lp, sim.fold.Lp); up(Fo.Ez, sim.fold.Ez);
  if (sim.cfg.flying_focus.present) {
    E.ffGf.reserve(sim.ffGf.size()); up(E.ffGf, sim.ffGf);
    E.ffGc.reserve(sim.ffGc.size()); up(E.ffGc, sim.ffGc);
  }
  const size_t cf = size_t(M + 1) * E.cnk * (N + 1), cc = size_t(M + 1) * E.cnk * N;
  E.nd = size_t(E.cnk) * N;
  for (int k = 0; k < 2; ++k) { E.Cb[k].init(cf, cc, E.nd); E.Cs[k].init(cf, cc, E.nd); }
  P.consistent = sim.cfg.numerics.beam_consistent ? 1 : 0;
  E.Fl.init(P.consistent ? cf : 1, P.consistent ? cc : 1, P.consistent ? E.nd : 1);
  up(E.Cb[E.iold].jr, sim.c0b.jr); up(E.Cb[E.iold].jp, sim.c0b.jp); up(E.Cb[E.iold].jz, sim.c0b.jz);
  par::upload(E.Cb[E.iold].rho.data(), sim.c0b.rho.data(), E.nd);
  par::upload(E.Cb[E.iold].rhoi.data(), sim.c0b.rhoi.data(), E.nd);
  // streaming currents of s^0 (zero at the start, from the checkpoint after a restart)
  up(E.Cs[E.iold].jr, sim.c0s.jr); up(E.Cs[E.iold].jp, sim.c0s.jp); up(E.Cs[E.iold].jz, sim.c0s.jz);
  par::upload(E.Cs[E.iold].rho.data(), sim.c0s.rho.data(), E.nd);
  par::upload(E.Cs[E.iold].rhoi.data(), sim.c0s.rhoi.data(), E.nd);
  for (int k = 0; k < 2; ++k) { E.pred[k].clear(size_t(M + 1) * (N + 1)); E.predP[k].clear(size_t(M + 1) * N); }
  E.solveScratch.clear(size_t(M + 1) * dev::SOLVE_SCRATCH * (N + 1));
  if (sim.sfilter.on()) {  // factors of the source filter (constant for the run)
    std::vector<cplx> band;
    for (const Banded5& B : sim.sfilter.vectorFactors())
      for (const cd& v : B.A) band.push_back(cplx(v.real(), v.imag()));
    E.filtBand.assign(band.data(), band.size());
    std::vector<double> sv;
    for (int k = 0; k < 3; ++k)
      for (int m = 0; m <= M; ++m) {
        const auto& v = sim.sfilter.scalarFactors(k)[m];
        sv.insert(sv.end(), v.begin(), v.end());
      }
    E.filtS.assign(sv.data(), sv.size());
    const size_t ns = size_t(M + 1) * N;
    E.filt = dev::FiltV{1, N, E.filtBand.data(), E.filtS.data(), E.filtS.data() + ns, E.filtS.data() + 2 * ns,
                        0, nullptr, nullptr};
    if (E.usePartition) E.filterPartition(sim.sfilter, M, N, E.filt, E.filtPart);
    E.filtScratch.clear(size_t(M + 1) * dev::filtScratchSize(N));
  }
  if (sim.bfilter.on()) {  // factors of the beam-current filter
    std::vector<cplx> band;
    for (const Banded5& B : sim.bfilter.vectorFactors())
      for (const cd& v : B.A) band.push_back(cplx(v.real(), v.imag()));
    E.bfiltBand.assign(band.data(), band.size());
    std::vector<double> sv;
    for (int k = 0; k < 3; ++k)
      for (int m = 0; m <= M; ++m) {
        const auto& v = sim.bfilter.scalarFactors(k)[m];
        sv.insert(sv.end(), v.begin(), v.end());
      }
    E.bfiltS.assign(sv.data(), sv.size());
    const size_t ns = size_t(M + 1) * N;
    E.bfilt = dev::FiltV{1, N, E.bfiltBand.data(), E.bfiltS.data(), E.bfiltS.data() + ns, E.bfiltS.data() + 2 * ns,
                         0, nullptr, nullptr};
    if (E.usePartition) E.filterPartition(sim.bfilter, M, N, E.bfilt, E.bfiltPart);
    E.bfiltScratch.clear(size_t(M + 1) * dev::filtScratchSize(N));
  }
#if !defined(GEM_BACKEND_CUDA) && !defined(GEM_EMULATE_GPU)
#if defined(_OPENMP)
  E.local = std::vector<dev::CurrStore>(size_t(omp_get_max_threads()));
#else
  E.local = std::vector<dev::CurrStore>(1);
#endif
  for (auto& L : E.local) L.init(size_t(M + 1) * (N + 1), size_t(M + 1) * N, size_t(N));
#endif
  // particles
  E.nBeam = int(sim.beam.size());
  E.beam.reserve(std::max<size_t>(1, sim.beam.size()));
  par::upload(E.beam.data(), sim.beam.data(), sim.beam.size());
  E.cnt.clear(dev::C_COUNT);
  E.lcnt.clear(dev::L_COUNT);
  E.bound.clear(1);
  E.freed.clear(std::max<size_t>(1, ionsCfg.size()));
  E.exitSt.clear(std::max<size_t>(1, ionsCfg.size() * E.zStride));
  E.hcnt[dev::C_BEAM] = E.nBeam;
  E.pushCounters();
  // particles that continue streaming in the next step (after a restart)
  E.nPprev = int(sim.pendingNext.size());
  E.pprev.reserve(std::max<size_t>(1, sim.pendingNext.size()));
  par::upload(E.pprev.data(), sim.pendingNext.data(), sim.pendingNext.size());
  const unsigned long long lc[dev::L_COUNT] = {(unsigned long long)sim.n_restreamed,
                                               (unsigned long long)sim.n_trapped_total,
                                               (unsigned long long)sim.n_restreamed_trapped};
  par::upload(E.lcnt.data(), lc, dev::L_COUNT);
  par::fence();
}

long Engine::trapSplitExtra(const Simulation& sim, size_t nFresh, long nOther) {
  const double qmax = sim.trapMaxCharge();
  const int nmax = sim.cfg.numerics.trap_split_max;
  if (!(qmax > 0.0) || nmax <= 1) return 0;
  long x = nOther * long(nmax - 1);
  for (size_t k = 0; k < nFresh && k < sim.stream.size(); ++k) {
    const Particle& p = sim.stream[k];
    x += trapPieces(p.q, qmax, nmax) - 1;
    if (isIon(p.sp) && p.sp != SPECIES_TRAPPED_ION) {
      const auto& I = sim.cfg.ions[ionIndex(p.sp)];
      x += trapPieces(I.Zmax * p.w, qmax, nmax) - trapPieces(p.q, qmax, nmax);  // the ion at higher charge
      if (I.ionization) x += long(std::max(0, I.Zmax - p.Zi)) * (trapPieces(p.w, qmax, nmax) - 1);
    }
  }
  return x;
}

// ----------------------------------------------------------------------------
//  one step s^0 -> s^1 (Simulation::step)
// ----------------------------------------------------------------------------
void Engine::step() {
  using namespace dev;
  EngineState& E = *st;
  // step of this s-level and its matrices (Simulation::beginStep)
  E.P.Delta = sim.Delta;
  E.P.trapExtra = (sim.cfg.numerics.trap_advance - 1.0) * sim.Delta;
  E.P.trapGamma = sim.cfg.numerics.trap_gamma;
  E.P.trapGammaIon = sim.cfg.numerics.trap_gamma_ion;
  E.P.trapQmax = sim.trapMaxCharge();
  E.P.trapNmax = sim.cfg.numerics.trap_split_max;
  E.P.src = sim.src;
  E.P.rWall = sim.rWall;
  E.P.theta = sim.cfg.numerics.theta;
  if (sim.solver.version() != E.triVersion) E.uploadMatrices(sim.solver, E.P.M);
  E.uploadDiel(sim.solver, E.P.M);
  extendWall();
  const Params P = E.P;
  const int M = P.M, Nz = P.Nz, N = P.N;
  const double Delta = P.Delta;
  const double s1 = sim.s0 + Delta;
  const int iters = sim.cfg.numerics.iterations;
  const int iold = E.iold, inew = 1 - iold;
  const FieldsV fo = E.fview(iold), fn = E.fview(inew);
  const CurrV c0b = E.bview(iold), c0s = E.sview(iold);
  const CurrV c1b = E.bview(inew), c1s = E.sview(inew);
  // numerics.beam_smooth_length: radial smoothing of the beam current, every half-cell (Simulation::smoothBeamRadially)
  auto smoothCurrent = [&](const CurrV cv) {
    if (!E.bfilt.on) return;
    const dev::FiltV BV = E.bfilt;
    cplx* fs = E.bfiltScratch.data();
    for (int n = cv.k0; n < cv.k0 + cv.nk; ++n)
      dev::launchFilter(M, N, BV, n, cv, fs);
  };
  auto smoothBeam = [&]() { smoothCurrent(c1b); };
  E.Cb[inew].zero();
  E.Cs[inew].zero();
  par::zero(E.freed.data(), E.freed.capacity());
  int* cnt = E.cnt.data();
  unsigned long long* lcnt = E.lcnt.data();
  Profile& prof = E.prof;
  prof.start();

  // ---- 1. beam push (fields of s^0)
  const bool repush = sim.cfg.numerics.beam_field == BEAM_FIELD_MEAN;
  const int nBeam0 = E.nBeam;
  const int nsubB = std::max(1, int(std::ceil(Delta / sim.cfg.numerics.beam_dz_max)));
  const double dzB = Delta / nsubB;
  const bool cons = P.consistent != 0;  // numerics.beam_consistent: the radial flux needs the map too
  if (repush || cons) {
    E.beamSave.reserve(std::max(1, nBeam0));
    E.beamMap.reserve(std::max(1, nBeam0));
    par::copy(E.beamSave.data(), E.beam.data(), size_t(nBeam0));
  }
  {
    Particle* beam = E.beam.data();
    par::forDyn(&cnt[C_BEAM], nullptr, E.nBeam,
                GEM_LAMBDA(long i) { pushBeamParticle(P, fo, beam[i], nsubB, dzB, lcnt, fo, 0.0); });
  }
  // compaction: alive -> beamTmp, slower than vz_min -> waiting list (pprev)
  E.beamTmp.reserve(std::max(1, E.nBeam));
  E.pprev.reserve(size_t(E.nPprev) + E.nBeam + 1, true);
  {
    E.hcnt[C_TMP] = 0;
    E.hcnt[C_PPREV] = E.nPprev;
    E.pushCounters();
    Particle *beam = E.beam.data(), *tmp = E.beamTmp.data(), *pprev = E.pprev.data();
    int* bmap = (repush || cons) ? E.beamMap.data() : nullptr;
    par::forDyn(&cnt[C_BEAM], nullptr, E.nBeam, GEM_LAMBDA(long i) {
      const Particle& p = beam[i];
      if (bmap) bmap[i] = -1;
      if (p.status == 0) {
        const int k = par::atomicFetchAdd(&cnt[C_TMP], 1);
        tmp[k] = p;
        if (bmap) bmap[i] = k;
      } else if (p.status == 3) {
        Particle q = p;
        q.status = WAITING;
        pprev[par::atomicFetchAdd(&cnt[C_PPREV], 1)] = q;
      }
    }, /*ordered=*/true);
    E.pullCounters();
    E.beam.swap(E.beamTmp);
    E.nBeam = E.hcnt[C_TMP];
    E.nPprev = E.hcnt[C_PPREV];
    E.hcnt[C_BEAM] = E.nBeam;
  }

  prof.stop(Profile::BEAM);
  // ---- 2. fresh plasma (host, same random numbers as the serial code)
  sim.loadFresh();
  const size_t nFresh = sim.stream.size();
  long bornCap = 0;  // (ids of the ionization RNG are set by loadFresh)
  for (size_t k = 0; k < nFresh; ++k) {
    const Particle& p = sim.stream[k];
    if (isIon(p.sp) && p.sp != SPECIES_TRAPPED_ION) {
      const auto& I = sim.cfg.ions[ionIndex(p.sp)];
      if (I.ionization) bornCap += std::max(0, I.Zmax - p.Zi);
    }
  }
  bornCap += long(E.nPprev) * E.maxSpan;
  const long streamCap = long(nFresh) + E.nPprev + bornCap + 1;
  E.stream.reserve(streamCap);
  if (iters > 1) E.backup.reserve(streamCap);
  E.born.reserve(bornCap + 1);
  E.pnext.reserve(streamCap);
  E.beam.reserve(size_t(E.nBeam) + streamCap + size_t(trapSplitExtra(sim, nFresh, E.nPprev)), true);
  E.beamTmp.reserve(E.beam.capacity());
  par::upload(E.stream.data(), sim.stream.data(), nFresh);
  {
    Particle *stream = E.stream.data(), *pprev = E.pprev.data();
    const long off = long(nFresh);
    par::forN(E.nPprev, GEM_LAMBDA(long i) {
      Particle q = pprev[i];
      q.status = WAITING;
      stream[off + i] = q;
    });
  }
  E.hcnt[C_STREAM] = int(nFresh) + E.nPprev;
  E.hcnt[C_BORN] = 0;
  E.hcnt[C_PNEXT] = 0;
  E.pushCounters();
  E.nPprev = 0;

  // ---- 3. deposit the beam list at s^1
  {
    Particle* beam = E.beam.data();
    par::forDyn(&cnt[C_BEAM], nullptr, E.nBeam, GEM_LAMBDA(long i) { depositBeam(P, c1b, beam[i]); });
  }
  filterBeamDev(c1b, sim.cfg.numerics.beam_filter);
  smoothBeam();
  if (cons) {  // charge-conserving radial flux of the step (Simulation::beamFlux)
    const CurrV fl = E.flview();
    E.Fl.zero();
    const Particle* start = (repush && E.nCc == nBeam0) ? E.ccStart.data() : E.beamSave.data();
    const Particle* beam = E.beam.data();
    const int* bmap = E.beamMap.data();
    par::forN(nBeam0, GEM_LAMBDA(long i) {
      const int k = bmap[i];
      if (k >= 0) fluxDeposit(P, fl, start[i], beam[k]);
    });
    filterBeamDev(fl, sim.cfg.numerics.beam_filter);
    smoothCurrent(fl);
    const int ck0 = E.ck0, cnk = E.cnk;
    const double th1 = 2.0 * P.theta, th0 = 2.0 - th1;
    par::forN(long(M + 1) * cnk, GEM_LAMBDA(long col) {
      const int m = int(col / cnk), k = ck0 + int(col % cnk);
      const cplx im(0.0, double(m));
      cplx cum;
      fl.jr[fl.f(m, k, 0)] = cplx();
      for (int j = 1; j <= N; ++j) {
        const int c = j - 1;
        cplx src = fl.jz[fl.c(m, k, c)] / Delta;
        if (m > 0) src = src + (im / P.g.c[c]) * (0.5 * (th0 * c0b.jp[c0b.c(m, k, c)] + th1 * c1b.jp[c1b.c(m, k, c)]));
        cum = cum + P.g.Ac[c] * src;
        fl.jr[fl.f(m, k, j)] = cum * (-1.0 / P.g.rho[j]);
      }
    });
    par::fence();
  }
  const size_t npf = size_t(M + 1) * (N + 1), npc = size_t(M + 1) * N;
  par::zero(E.pred[1 - E.ip].data(), npf);
  par::zero(E.predP[1 - E.ip].data(), npc);
  prof.stop(Profile::LOAD);

  // ---- 4. zeta march (bound electrons: densities and fresh atoms on the host, the medium on the device)
  if (sim.bound.on) {
    sim.boundBegin(sim.s0, s1);
    E.sim_bound_sp = sim.cfg.bound.ionIndex;
    E.uploadBound(sim.bound, M, N);
  }
  march(MarchSpec{Nz - 1, 0, s1, streamCap, bornCap, nullptr, nullptr, nullptr});
  if (sim.bound.on) {
    E.downloadBound(sim.bound);
    sim.bound.diagRear(sim.bound.st1);
  }
  Particle* stream = E.stream.data();
  const int streamCapI = int(streamCap);
  // ---- 4b. beam_field = mean (Simulation::step): the beam is pushed again from s^0 in (F^0 + F^1)/2 and
  // its current of s^1 is deposited anew; particles lost or returned to streaming in the first push keep
  // that outcome, and a particle that the second push would lose keeps its first-push state
  if (repush) {
    E.pullCounters();
    const int nSurv = E.nBeam, nAll = E.hcnt[C_BEAM];
    E.lcntScratch.clear(dev::L_COUNT);
    Particle *save = E.beamSave.data(), *beam = E.beam.data();
    const int* bmap = E.beamMap.data();
    unsigned long long* lsc = E.lcntScratch.data();
    if (cons) {  // the first-push states: start of the next radial flux (Simulation::remeanBeam)
      E.ccStart.reserve(std::max(1, nAll));
      par::copy(E.ccStart.data(), E.beam.data(), size_t(nAll));
      E.nCc = nAll;
    }
    par::forN(nBeam0, GEM_LAMBDA(long i) {
      const int k = bmap[i];
      if (k < 0) return;
      Particle q = save[i];
      pushBeamParticle(P, fo, q, nsubB, dzB, lsc, fn, 0.5);
      if (q.status == 0) beam[k] = q;
    });
    E.Cb[inew].zero();
    par::forN(nSurv, GEM_LAMBDA(long i) { depositBeam(P, c1b, beam[i]); });
    filterBeamDev(c1b, sim.cfg.numerics.beam_filter);
    smoothBeam();
    // particles trapped during the march: deposited unfiltered, as in the march
    par::forN(nAll - nSurv, GEM_LAMBDA(long i) { depositBeam(P, c1b, beam[nSurv + i]); });
    par::fence();
  }

  // ---- 5. charge states of the ions leaving the window, absorber
  double* exitSt = E.exitSt.data();
  const int zs = E.zStride;
  par::zero(exitSt, E.exitSt.capacity());
  par::forDyn(&cnt[C_STREAM], nullptr, streamCapI, GEM_LAMBDA(long i) {
    const Particle& p = stream[i];
    if (p.status == 0 && isIon(p.sp) && p.sp != SPECIES_TRAPPED_ION)
      par::atomicAddD(&exitSt[size_t(ionIndex(p.sp)) * zs + p.Zi], p.w);
  });
  if (sim.cfg.grid.r_absorber < sim.g.rho[N]) {
    if (sim.hasIncident) {  // file lasers fed through the layer: incident field of the level s1 (host)
      sim.prepareIncident(s1, sim.sLo, sim.sHi);
      E.incF.assign(reinterpret_cast<const cplx*>(sim.incF.data()), sim.incF.size());
      E.incC.assign(reinterpret_cast<const cplx*>(sim.incC.data()), sim.incC.size());
    }
    absorbSlices(sim.sLo, sim.sHi, s1, false);  // the stored slices with data (the whole window: 0 ... Nz-1)
  }  // ---- 6. counters, swap levels
  E.pullCounters();
  E.nBeam = E.hcnt[C_BEAM];
  // slow trapped particles continue streaming in the next step
  E.pprev.swap(E.pnext);
  E.nPprev = E.hcnt[C_PNEXT];
  E.iold = inew;
  sim.s0 = s1;
  ++sim.step_no;
  prof.stop(Profile::END);
}

// ----------------------------------------------------------------------------
//  the zeta march over the slices nHi ... nLo (Simulation::march, PipelineRun::step); E.stream holds the
//  streaming particles (counters C_STREAM, C_BORN = 0, C_PNEXT), c1b the beam current of the level
// ----------------------------------------------------------------------------

void Engine::march(const MarchSpec& ms) {
  using namespace dev;
  EngineState& E = *st;
  const Params P = E.P;
  const int M = P.M, Nz = P.Nz, N = P.N;
  const double Delta = P.Delta, s1 = ms.s1;
  const int iters = sim.cfg.numerics.iterations;
  const bool predZ = sim.cfg.numerics.predictor == 1;  // numerics.predictor = zeta
  const int iold = E.iold, inew = 1 - iold;
  const FieldsV fo = E.fview(iold), fn = E.fview(inew);
  const CurrV c0b = E.bview(iold), c0s = E.sview(iold);
  const CurrV c1b = E.bview(inew), c1s = E.sview(inew);
  const CurrV fl = E.flview();
  int* cnt = E.cnt.data();
  unsigned long long* lcnt = E.lcnt.data();
  Profile& prof = E.prof;
  const long streamCap = ms.streamCap, bornCap = ms.bornCap;
  const size_t npf = size_t(M + 1) * (N + 1), npc = size_t(M + 1) * N;
  // bound electrons (BoundMedium::level0, level1, project): kernels over the nodes and the modes
  auto boundProject = [&](const double* x, cplx* fr, cplx* fp) {
    const BoundV B = P.bound;
    const int Nn = N;
    par::forN(long(M + 1) * N, GEM_LAMBDA(long idx) {
      const int m = int(idx / Nn), i = int(idx % Nn);
      cplx a, b;
      if (i < B.nc)
        for (int k = 0; k < B.nphi; ++k) {
          const double v = x[size_t(i) * B.nphi + k];
          if (v == 0.0) continue;
          const cplx e(B.cs[k], -B.sn[k]);
          cplx em(1.0, 0.0);
          for (int q = 0; q < m; ++q) em = em * e;
          a += (v * B.cs[k]) * em;
          b += (-v * B.sn[k]) * em;
        }
      const double sc = 1.0 / B.nphi;
      B.jrc[idx] = a * sc;
      fp[idx] = b * sc;
    });
    par::forN(long(M + 1) * (N + 1), GEM_LAMBDA(long idx) {
      const int m = int(idx / (Nn + 1)), i = int(idx % (Nn + 1));
      if (i == 0) { fr[idx] = cplx(); return; }
      const cplx aa = B.jrc[size_t(m) * Nn + i - 1], bb = (i < Nn) ? B.jrc[size_t(m) * Nn + i] : cplx();
      fr[idx] = 0.5 * (aa + bb);
    });
  };
  auto boundLevel0 = [&](int n) {
    const BoundV B = P.bound;
    const GridV gg = P.g;
    const double h = P.zv.len(n);
    const int MM = M;
    par::forN(long(B.nc) * B.nphi, GEM_LAMBDA(long j) {
      const int i = int(j / B.nphi), k = int(j % B.nphi);
      const double En = boundField(B, gg, fo, MM, n, i, k);
      if (B.na0[i] == 0.0) { B.Jx[j] = 0.0; B.Ex0[j] = En; return; }
      const double P1 = blochP(B.L, B.st0[j]);
      double g0 = 0, g1 = 0, g2 = 0;
      if (B.ion) boundRates(B, B.Ex0[j], En, g0, g1, g2);
      blochStep(B.L, B.st0[j], B.Ex0[j], En, h, g0, g1, g2);
      B.Jx[j] = 2.0 * B.na0[i] * (blochP(B.L, B.st0[j]) - P1) / h - B.Jr0[j];
      B.Jr0[j] = B.Jx[j];
      B.Ex0[j] = En;
    });
    boundProject(B.Jx, B.J0r, B.J0p);
  };
  auto boundLevel1 = [&](int n, bool commit) {
    const BoundV B = P.bound;
    const GridV gg = P.g;
    const double h = P.zv.len(n);
    const int MM = M;
    par::forN(long(B.nc) * B.nphi, GEM_LAMBDA(long j) {
      const int i = int(j / B.nphi), k = int(j % B.nphi);
      const double En = boundField(B, gg, fn, MM, n, i, k);
      if (B.na1[i] == 0.0) {
        B.Jx[j] = 0.0; B.Hx[j] = 0.0;
        if (commit) { B.Jr1[j] = 0.0; B.Ex1[j] = En; }
        return;
      }
      BlochNode q = B.st1[j];
      const double P1 = blochP(B.L, q);
      double g0 = 0, g1 = 0, g2 = 0;
      if (B.ion) boundRates(B, B.Ex1[j], En, g0, g1, g2);
      blochStep(B.L, q, B.Ex1[j], En, h, g0, g1, g2);
      B.Hx[j] = B.na1[i] * (blochP(B.L, q) - P1) / h;
      B.Jx[j] = 2.0 * B.Hx[j] - B.Jr1[j];
      if (commit) { B.st1[j] = q; B.Ex1[j] = En; B.Jr1[j] = B.Jx[j]; }
    });
    boundProject(B.Jx, B.J1r, B.J1p);
    boundProject(B.Hx, B.Hr, B.Hp);
  };
  // dielectric: the running polarization currents are zero ahead of the window (or come from the front rank)
  if (P.diel.on) {
    par::zero(E.dielJ.data(), E.dielJ.capacity());
    if (ms.bm && ms.bm->dielFront) {
      const std::vector<cd>& v = *ms.bm->dielFront;
      if (v.size() != 2 * (npf + npc)) throw std::runtime_error("dielectric: polarization message of the wrong size");
      std::vector<cplx> h(v.size());
      for (size_t i = 0; i < v.size(); ++i) h[i] = cplx(v[i].real(), v[i].imag());
      const int p = (ms.nHi + 1) & 1;
      cplx* J = E.dielJ.data();
      par::upload(J + p * npf, h.data(), npf);                                   // J^0_r
      par::upload(J + 2 * npf + p * npc, h.data() + npf, npc);                  // J^0_phi
      par::upload(J + 2 * npf + 2 * npc + p * npf, h.data() + npf + npc, npf);  // J^1_r
      par::upload(J + 4 * npf + 2 * npc + p * npc, h.data() + 2 * npf + npc, npc);
    }
  }
  // ---- 4. zeta march
  Particle *stream = E.stream.data(), *backup = E.backup.data(), *born = E.born.data();
  const bool blockMode = ms.bm != nullptr;
  Particle *beamL = blockMode ? E.trapList.data() : E.beam.data(), *pnext = E.pnext.data();
  const int beamCap = int(blockMode ? E.trapList.capacity() : E.beam.capacity()), pnextCap = int(E.pnext.capacity());
  const int nHi = ms.nHi, nLo = ms.nLo;
  const cplx *belowR = ms.belowR, *belowP = ms.belowP;
  int done = 0;
  const int bornCapI = int(bornCap + 1), streamCapI = int(streamCap);
  double* boundPtr = E.bound.data();
  double* freed = E.freed.data();
  const TriV *Tf = E.Tf.data(), *Tc = E.Tc.data();
  cplx* scratch = E.solveScratch.data();
  const bool ions = P.nIons > 0;
  const double vz_beam = P.vz_beam;
  const uint64_t keyStep = ionKeyStep(P.seed, sim.step_no);

  for (int n = nHi; n >= nLo; --n) {
    cplx* predR = E.pred[E.ip].data();
    cplx* predPc = E.predP[E.ip].data();
    const cplx* predRprev = E.pred[1 - E.ip].data();
    const cplx* predPprev = E.predP[1 - E.ip].data();
    if (P.diel.on) {  // J^0 of slice n from the slices n, n+1 of s^0 (FieldSolver::dielLevel0)
      const DielV Dv = P.diel;
      const int pn = n & 1, pa = (n + 1) & 1;
      const double h = P.zv.len(n);
      par::forN(long(npf), GEM_LAMBDA(long idx) {
        const int m = int(idx / (N + 1)), i = int(idx % (N + 1));
        const double x = Dv.chiF0[i];
        Dv.J0r[pn * npf + idx] =
            (x == 0.0 || i == 0)
                ? cplx()
                : -1.0 * Dv.J0r[pa * npf + idx] - (x / h) * ((fo.Rr[fo.f(m, n + 1, i)] + fo.Lr[fo.f(m, n + 1, i)]) -
                                                         (fo.Rr[fo.f(m, n, i)] + fo.Lr[fo.f(m, n, i)]));
      });
      par::forN(long(npc), GEM_LAMBDA(long idx) {
        const int m = int(idx / N), i = int(idx % N);
        const double x = Dv.chiC0[i];
        Dv.J0p[pn * npc + idx] =
            (x == 0.0) ? cplx()
                       : -1.0 * Dv.J0p[pa * npc + idx] - (x / h) * ((fo.Rp[fo.c(m, n + 1, i)] + fo.Lp[fo.c(m, n + 1, i)]) -
                                                                (fo.Rp[fo.c(m, n, i)] + fo.Lp[fo.c(m, n, i)]));
      });
    }
    if (P.bound.on) boundLevel0(n);  // J^0 of the bound electrons at slice n
    for (int it = 0; it < iters; ++it) {
      // prepare: predicted j^1 at n-1, predictor fields, zero half-cell n, |E| bound
      par::teams(1, GEM_LAMBDA(const Team& t) {
        if (it == 0) {
          par::teamFor(t, int(npf), [&](int idx) {
            const int m = idx / (N + 1), i = idx % (N + 1);
            predR[idx] = (n > 0) ? ((n == nLo && belowR) ? belowR[idx] : c1b.jr[c1b.f(m, n - 1, i)]) + c0s.jr[c0s.f(m, n - 1, i)]
                                 : cplx();
            fn.Rr[fn.f(m, n, i)] = fo.Rr[fo.f(m, n, i)];
            fn.Lr[fn.f(m, n, i)] = fo.Lr[fo.f(m, n, i)];
            fn.Bz[fn.f(m, n, i)] = fo.Bz[fo.f(m, n, i)];
          });
          par::teamFor(t, int(npc), [&](int idx) {
            const int m = idx / N, i = idx % N;
            predPc[idx] = (n > 0) ? ((n == nLo && belowP) ? belowP[idx] : c1b.jp[c1b.c(m, n - 1, i)]) + c0s.jp[c0s.c(m, n - 1, i)]
                                  : cplx();
            fn.Rp[fn.c(m, n, i)] = fo.Rp[fo.c(m, n, i)];
            fn.Lp[fn.c(m, n, i)] = fo.Lp[fo.c(m, n, i)];
            fn.Ez[fn.c(m, n, i)] = fo.Ez[fo.c(m, n, i)];
          });
        }
        par::teamFor(t, int(npf), [&](int idx) {
          const int m = idx / (N + 1), i = idx % (N + 1);
          c1s.jr[c1s.f(m, n, i)] = cplx();
        });
        par::teamFor(t, int(npc), [&](int idx) {
          const int m = idx / N, i = idx % N;
          c1s.jp[c1s.c(m, n, i)] = cplx();
          c1s.jz[c1s.c(m, n, i)] = cplx();
        });
        par::teamFor(t, N, [&](int i) {
          c1s.rho[c1s.d(n, i)] = 0.0;
          c1s.rhoi[c1s.d(n, i)] = 0.0;
        });
        if (t.leader()) cnt[C_BORN] = 0;
        if (ions) {
          t.barrier();
          double bnd = 0.0;
          for (int sl = n + 1; sl >= n; --sl) {
            double b = 0.0;
            for (int m = 0; m <= M; ++m) {
              double er = 0, ep = 0, ez = 0;
              par::teamFor(t, N + 1, [&](int i) {
                er = fmax(er, 0.5 * cabs(fn.Rr[fn.f(m, sl, i)] + fn.Lr[fn.f(m, sl, i)]));
              });
              par::teamFor(t, N, [&](int i) {
                ep = fmax(ep, 0.5 * cabs(fn.Rp[fn.c(m, sl, i)] + fn.Lp[fn.c(m, sl, i)]));
                ez = fmax(ez, cabs(fn.Ez[fn.c(m, sl, i)]));
              });
              er = par::teamMax(t, er);
              ep = par::teamMax(t, ep);
              ez = par::teamMax(t, ez);
              b += (m == 0 ? 1.0 : 2.0) * sqrt(er * er + ep * ep + ez * ez);
            }
            bnd = fmax(bnd, 2.0 * b);
          }
          if (t.leader()) *boundPtr = bnd;
        }
      });
      prof.stop(Profile::PREP);
      // predictor-corrector: every pass starts from the same particles
      if (iters > 1) {
        if (it == 0) par::forDyn(&cnt[C_STREAM], nullptr, streamCapI, GEM_LAMBDA(long i) { backup[i] = stream[i]; });
        else par::forDyn(&cnt[C_STREAM], nullptr, streamCapI, GEM_LAMBDA(long i) { stream[i] = backup[i]; });
      }
      prof.stop(Profile::COPY);
      // push, deposit, ionize
      const Ionizer Z{born, cnt, bornCapI, ionKeySlice(keyStep, n, it)};
#if defined(GEM_BACKEND_CUDA) || defined(GEM_EMULATE_GPU)
      par::forDyn(&cnt[C_STREAM], nullptr, streamCapI, GEM_LAMBDA(long i) {
        streamParticle<true>(P, fn, c1s, n, stream[i], n, s1, ions ? *boundPtr : 0.0, Z);
      });
#else
      // CPU: every thread deposits into a private buffer of half-cell n (no
      // atomics); the buffers are summed in a fixed order afterwards
      {
        const long ns = cnt[C_STREAM];
        const double bnd = ions ? *boundPtr : 0.0;
        const int nt = int(E.local.size());
#if defined(_OPENMP)
#pragma omp parallel num_threads(nt) if (ns > 256)
#endif
        {
#if defined(_OPENMP)
          const int tid = omp_get_thread_num();
#else
          const int tid = 0;
#endif
          E.local[tid].zero();
          const CurrV L = E.local[tid].view(M, 1, N, 0, 1);
#if defined(_OPENMP)
#pragma omp for schedule(static)
#endif
          for (long i = 0; i < ns; ++i) streamParticle<false>(P, fn, L, 0, stream[i], n, s1, bnd, Z);
        }
        const int nused = (ns > 256) ? nt : 1;
        std::vector<CurrV> lv;
        for (int k = 0; k < nused; ++k) lv.push_back(E.local[k].view(M, 1, N, 0, 1));
        const CurrV* L = lv.data();
        par::forN(long(npf), GEM_LAMBDA(long idx) {
          const int m = int(idx / (N + 1)), i = int(idx % (N + 1));
          cplx a;
          for (int k = 0; k < nused; ++k) a += L[k].jr[idx];
          c1s.jr[c1s.f(m, n, i)] += a;
        });
        par::forN(long(npc), GEM_LAMBDA(long idx) {
          const int m = int(idx / N), i = int(idx % N);
          cplx a, b;
          for (int k = 0; k < nused; ++k) { a += L[k].jp[idx]; b += L[k].jz[idx]; }
          c1s.jp[c1s.c(m, n, i)] += a;
          c1s.jz[c1s.c(m, n, i)] += b;
        });
        par::forN(long(N), GEM_LAMBDA(long i) {
          double a = 0, b = 0;
          for (int k = 0; k < nused; ++k) { a += L[k].rho[i]; b += L[k].rhoi[i]; }
          c1s.rho[c1s.d(n, i)] += a;
          c1s.rhoi[c1s.d(n, i)] += b;
        });
      }
#endif
      if (E.filt.on) {  // plasma.smooth_length: one team per mode
        const dev::FiltV FV = E.filt;
        cplx* fs = E.filtScratch.data();
        dev::launchFilter(M, N, FV, n, c1s, fs);
      }
      // numerics.predictor = zeta (Simulation::march): j^1 of half-cell n-1 = j^0 + the change extrapolated from n, n+1
      // (half-cell n + 1 above an MPI block: the change sent by the front rank)
      if (predZ && n > 0 && n + 1 < Nz && (n + 1 <= nHi || ms.frontDR)) {
        const bool own = n + 1 <= nHi;
        const cplx *dR = ms.frontDR, *dP = ms.frontDP;
        par::forN(long(npf), GEM_LAMBDA(long idx) {
          const int m = int(idx / (N + 1)), i = int(idx % (N + 1));
          const cplx b = (n == nLo && belowR) ? belowR[idx] : c1b.jr[c1b.f(m, n - 1, i)];
          const cplx d1 = own ? c1s.jr[c1s.f(m, n + 1, i)] - c0s.jr[c0s.f(m, n + 1, i)] : dR[idx];
          predR[idx] = b + c0s.jr[c0s.f(m, n - 1, i)] + 2.0 * (c1s.jr[c1s.f(m, n, i)] - c0s.jr[c0s.f(m, n, i)]) - d1;
        });
        par::forN(long(npc), GEM_LAMBDA(long idx) {
          const int m = int(idx / N), i = int(idx % N);
          const cplx b = (n == nLo && belowP) ? belowP[idx] : c1b.jp[c1b.c(m, n - 1, i)];
          const cplx d1 = own ? c1s.jp[c1s.c(m, n + 1, i)] - c0s.jp[c0s.c(m, n + 1, i)] : dP[idx];
          predPc[idx] = b + c0s.jp[c0s.c(m, n - 1, i)] + 2.0 * (c1s.jp[c1s.c(m, n, i)] - c0s.jp[c0s.c(m, n, i)]) - d1;
        });
      }
      prof.stop(Profile::PUSH);
      if (P.bound.on) boundLevel1(n, false);  // the medium current with the fields of this pass
      // field solve, one team per mode
      par::teams(M + 1, GEM_LAMBDA(const Team& t) {
        const int m = t.league;
        solveSliceTeam(t, P, m, n, fo, fn, c0b, c0s, c1b, c1s, predR, predPc, Tf, Tc,
                       scratch + size_t(m) * SOLVE_SCRATCH * (N + 1), fl);
      });
      prof.stop(Profile::SOLVE);
    }
    if (P.bound.on) {  // slice n is final: commit the atoms, correct R, L of slice n (Simulation::march)
      const BoundV B = P.bound;
      par::forN(long(npf), GEM_LAMBDA(long idx) { B.sJ1r[idx] = B.J1r[idx]; B.sHr[idx] = B.Hr[idx]; });
      par::forN(long(npc), GEM_LAMBDA(long idx) { B.sJ1p[idx] = B.J1p[idx]; B.sHp[idx] = B.Hp[idx]; });
      boundLevel1(n, true);
      const double qR = Delta * P.theta, qL = 0.5 * P.zv.len(n);
      const int K = P.wK;
      par::forN(long(npf), GEM_LAMBDA(long idx) {
        const int m = int(idx / (N + 1)), i = int(idx % (N + 1));
        if (i == 0 || i > K) return;
        fn.Rr[fn.f(m, n, i)] -= qR * (B.J1r[idx] - B.sJ1r[idx]);
        fn.Lr[fn.f(m, n, i)] -= qL * (B.Hr[idx] - B.sHr[idx]);
      });
      par::forN(long(npc), GEM_LAMBDA(long idx) {
        const int m = int(idx / N), i = int(idx % N);
        if (i >= K) return;
        fn.Rp[fn.c(m, n, i)] -= qR * (B.J1p[idx] - B.sJ1p[idx]);
        fn.Lp[fn.c(m, n, i)] -= qL * (B.Hp[idx] - B.sHp[idx]);
      });
    }
    // freed electrons join the streaming list; trapped particles -> beam list
    // (fast) or next step (slow)
    par::forDyn(&cnt[C_STREAM], &cnt[C_BORN], streamCapI, GEM_LAMBDA(long i) {
      const int ns = cnt[C_STREAM];
      if (i >= ns) {
        const Particle& e = born[i - ns];
        if (i < streamCapI) stream[i] = e; else cnt[C_OVERFLOW] = 1;
        par::atomicAddD(&freed[ionizedIndex(e.sp)], e.w);
        return;
      }
      Particle& p = stream[i];
      if (p.status != 1) return;
      Particle t = p;
      t.status = 0;
      t.z = s1;
      p.status = 2;  // leaves the streaming list
      if (t.uz / gammaOf(t) >= vz_beam) {
        if (t.sp == SPECIES_PLASMA) t.sp = SPECIES_TRAPPED;
        else if (isIonizationElectron(t.sp)) t.sp = SPECIES_TRAPPED_IONIZED_BASE - ionizedIndex(t.sp);
        else if (isIon(t.sp)) t.sp = SPECIES_TRAPPED_ION;
        // whole window: on the beam list; MPI block: to the list of trapped particles (the host routes them)
        // heavy ones as pieces over their radial cell (numerics.trap_max_charge, Simulation::trapToBeam)
        const int np = trapPieces(t.q, P.trapQmax, P.trapNmax);
        double h = 0.0;
        if (np > 1) {
          const double r = sqrt(t.x * t.x + t.y * t.y);
          int a = GridV::upper(P.g.rho, P.N + 1, r) - 1;
          a = a < 0 ? 0 : (a > P.N - 1 ? P.N - 1 : a);
          h = P.g.rho[a + 1] - P.g.rho[a];
        }
        const int j = par::atomicFetchAdd(&cnt[blockMode ? C_TRAP : C_BEAM], np);
        for (int k = 0; k < np; ++k) {
          const Particle u = trapPiece(t, k, np, h);
          if (j + k < beamCap) beamL[j + k] = u; else cnt[C_OVERFLOW] = 1;
          depositBeam(P, c1b, u);
        }
        par::atomicAddU64(&lcnt[L_TRAPPED], 1ULL);
      } else {
        const int j = par::atomicFetchAdd(&cnt[C_PNEXT], 1);
        if (j < pnextCap) pnext[j] = t; else cnt[C_OVERFLOW] = 1;
      }
    }, /*ordered=*/true);
    prof.stop(Profile::POST);
    // half-cell n is final: correct R at slice n+1 for the predicted j^1_{n+1/2}
    par::teams(1, GEM_LAMBDA(const Team& t) {
      if (n + 1 <= Nz - 1) {
        const double q = 0.5 * P.theta * Delta * P.zv.wLo(n + 1);
        par::teamFor(t, int(npf), [&](int idx) {
          const int m = idx / (N + 1), i = idx % (N + 1);
          if (i == 0 || i > P.wK) return;  // inside the wall: faces <= K
          const cplx jt = c1b.jr[c1b.f(m, n, i)] + c1s.jr[c1s.f(m, n, i)];
          if (P.diel.on) {  // R and L follow the local relation of the medium (FieldSolver::dielCorrection)
            const double h1 = P.zv.len(n + 1), tD = P.theta * Delta, x = P.diel.chiF1[i];
            const double mu = 1.0 / (1.0 + tD * x / h1 + 0.25 * x);
            const cplx dP = -q * (jt - predRprev[idx]);
            fn.Rr[fn.f(m, n + 1, i)] += (1.0 - tD * x * mu / h1) * dP;
            fn.Lr[fn.f(m, n + 1, i)] += (-0.25 * x * mu) * dP;
            return;
          }
          fn.Rr[fn.f(m, n + 1, i)] -= q * (jt - predRprev[idx]);
        });
        par::teamFor(t, int(npc), [&](int idx) {
          const int m = idx / N, i = idx % N;
          if (i >= P.wK) return;  // centres < K
          const cplx jt = c1b.jp[c1b.c(m, n, i)] + c1s.jp[c1s.c(m, n, i)];
          if (P.diel.on) {
            const double h1 = P.zv.len(n + 1), tD = P.theta * Delta, x = P.diel.chiC1[i];
            const double mu = 1.0 / (1.0 + tD * x / h1 + 0.25 * x);
            const cplx dP = -q * (jt - predPprev[idx]);
            fn.Rp[fn.c(m, n + 1, i)] += (1.0 - tD * x * mu / h1) * dP;
            fn.Lp[fn.c(m, n + 1, i)] += (-0.25 * x * mu) * dP;
            return;
          }
          fn.Rp[fn.c(m, n + 1, i)] -= q * (jt - predPprev[idx]);
        });
      }
      t.barrier();
      if (t.leader()) {
        cnt[C_STREAM] += cnt[C_BORN];
        cnt[C_BORN] = 0;
      }
    });
    prof.stop(Profile::CORR);
    E.ip = 1 - E.ip;
    if (blockMode) {  // MPI block: slice n+1 is final (absorber, as PipelineRun::step); the R message
      if (n + 1 <= Nz - 1) absorbSlices(n + 1, n + 2, s1, ms.bm->iF + ms.bm->iC <= 2 * N);
      if (++done == ms.bm->callAfter && ms.bm->after) {
        E.pullCounters();
        ms.bm->after();
      }
    }
  }

}

// ----------------------------------------------------------------------------
//  radial absorber of fnew on the slices [n0, n1) (Simulation::absorber); file lasers fed through the layer:
//  E.incF / incC hold the incident field of the level (sim.prepareIncident). keep: the values before the
//  absorber of faces >= iF and centres >= iC go to E.preAbs (MPI block, beam_field = mean)
// ----------------------------------------------------------------------------
namespace dev {
// terms of the flying focus at one level (FlyingFocusConfig::terms, Simulation::ffInc), passed by value to the kernel
struct FFTab {
  int nt = 0;
  int m[16], conj[16];
  size_t of[16], oc[16];                // offsets of the component in ffGf, ffGc
  double w[16], rps[16], c[16], s[16];  // c + i s = e^{-i kappa_c s1}
};
}  // namespace dev

void Engine::absorbSlices(int n0, int n1, double s1, bool keep) {
  using namespace dev;
  EngineState& E = *st;
  const Params P = E.P;
  const int M = P.M, N = P.N;
  const double ra = sim.cfg.grid.r_absorber, rm = sim.g.rho[N], str = sim.cfg.grid.absorber_strength;
  if (ra >= rm || n1 <= n0) return;
  const FieldsV fn = E.fview(1 - E.iold);
  const GridV g = P.g;
  // flying focus: R relaxes to the incident field of the terms (Simulation::ffInc, absorber)
  const bool ff = sim.cfg.flying_focus.present;
  const cplx* Gf = ff ? E.ffGf.data() : nullptr;
  const cplx* Gc = ff ? E.ffGc.data() : nullptr;
  FFTab T;
  if (ff) {
    for (const auto& t : sim.ffTerms) {
      const int k = T.nt++;
      const double ph = -sim.cfg.flying_focus.comps[t.comp].kappa() * s1;
      T.m[k] = t.m; T.conj[k] = t.conj; T.w[k] = t.w; T.rps[k] = t.rps; T.c[k] = cos(ph); T.s[k] = sin(ph);
      T.of[k] = t.comp * sim.ffStrideF; T.oc[k] = t.comp * sim.ffStrideC;
    }
  }
  const bool hinc = sim.hasIncident;
  const int iaF = sim.iaF, iaC = sim.iaC, nLF = sim.nLF, nLC = sim.nLC;
  const cplx* iF = hinc ? E.incF.data() : nullptr;
  const cplx* iC = hinc ? E.incC.data() : nullptr;
  const int nS = n1 - n0, ffN0 = sim.ffN0, nLo = sim.nLo, nInc = sim.nInc;
  // values before the absorber: per slice and mode the faces >= kF, then the centres >= kC
  cplx* pre = keep ? E.preAbs.data() : nullptr;
  const int kF = E.preF, kC = E.preC, fn0 = E.fn0;
  const size_t pw = E.preW, pm = size_t(N + 1 - kF) + size_t(N - kC);
  if (keep)
    for (int n = n0; n < n1; ++n) E.preHave[size_t(n - fn0)] = 1;
  par::forN(long(M + 1) * nS * (N + 1), GEM_LAMBDA(long idx) {
    const int i = int(idx % (N + 1));
    const long mn = idx / (N + 1);
    const int m = int(mn / nS), nn = n0 + int(mn % nS);
    auto dmp = [&](double r) {
      if (r <= ra) return 1.0;
      const double x = (r - ra) / (rm - ra);
      return fmax(0.0, 1.0 - str * x * x);
    };
    cplx* pv = pre ? pre + size_t(nn - fn0) * pw + size_t(m) * pm : nullptr;
    if (pv && i >= kF) pv[i - kF] = fn.Rr[fn.f(m, nn, i)];
    if (pv && i < N && i >= kC) pv[size_t(N + 1 - kF) + i - kC] = fn.Rp[fn.c(m, nn, i)];
    // incident field of the flying focus in mode m: R_r += w Y, R_phi += i rps w Y, Y = G e^{-i kappa s1} or conj
    auto ffInc = [&](const cplx* G, bool face) {
      cplx inc;
      for (int k = 0; k < T.nt; ++k) {
        if (T.m[k] != m) continue;
        const cplx Gv = face ? G[T.of[k] + size_t(nn - ffN0) * (N + 1) + i] : G[T.oc[k] + size_t(nn - ffN0) * N + i];
        const cplx U(Gv.re * T.c[k] - Gv.im * T.s[k], Gv.re * T.s[k] + Gv.im * T.c[k]);
        const cplx Y = T.conj[k] ? cplx(U.re, -U.im) : U;
        inc += face ? T.w[k] * Y : cplx(-T.rps[k] * T.w[k] * Y.im, T.rps[k] * T.w[k] * Y.re);
      }
      return inc;
    };
    const double df = dmp(g.rho[i]);
    if (df < 1.0) {
      cplx c = ff ? ffInc(Gf, true) : cplx();
      if (hinc && i >= iaF) c += iF[(size_t(m) * nInc + nn - nLo) * nLF + i - iaF];
      const cplx R = fn.Rr[fn.f(m, nn, i)];
      fn.Rr[fn.f(m, nn, i)] = cplx(c.re + df * (R.re - c.re), c.im + df * (R.im - c.im));
    }
    if (i < N) {
      const double dc = dmp(g.c[i]);
      if (dc < 1.0) {
        cplx c = ff ? ffInc(Gc, false) : cplx();
        if (hinc && i >= iaC) c += iC[(size_t(m) * nInc + nn - nLo) * nLC + i - iaC];
        const cplx R = fn.Rp[fn.c(m, nn, i)];
        fn.Rp[fn.c(m, nn, i)] = cplx(c.re + dc * (R.re - c.re), c.im + dc * (R.im - c.im));
      }
    }
  });
}
// ============================================================================
//  MPI pipeline: the march of the block of a rank (see engine.hpp)
// ============================================================================
void Engine::putFields(int level, int lo, int hi) {
  EngineState& E = *st;
  const Fields& H = level == 0 ? sim.fold : sim.fnew;
  dev::FieldStore& D = E.F[level == 0 ? E.iold : 1 - E.iold];
  lo = std::max(lo, H.n0);
  hi = std::min(hi, H.n0 + H.ns);
  if (hi <= lo) return;
  const int N = H.N;
  for (int m = 0; m <= H.M; ++m) {
    const size_t of = H.f(m, lo, 0), oc = H.c(m, lo, 0), nf = size_t(hi - lo) * (N + 1), nc = size_t(hi - lo) * N;
    auto up = [&](par::Array<cplx>& d, const std::vector<cd>& h, size_t o, size_t n) {
      par::upload(d.data() + o, reinterpret_cast<const cplx*>(h.data()) + o, n);
    };
    up(D.Rr, H.Rr, of, nf); up(D.Lr, H.Lr, of, nf); up(D.Bz, H.Bz, of, nf);
    up(D.Rp, H.Rp, oc, nc); up(D.Lp, H.Lp, oc, nc); up(D.Ez, H.Ez, oc, nc);
  }
}

void Engine::getFields(int level, int lo, int hi) {
  EngineState& E = *st;
  Fields& H = level == 0 ? sim.fold : sim.fnew;
  dev::FieldStore& D = E.F[level == 0 ? E.iold : 1 - E.iold];
  lo = std::max(lo, H.n0);
  hi = std::min(hi, H.n0 + H.ns);
  if (hi <= lo) return;
  par::fence();
  const int N = H.N;
  for (int m = 0; m <= H.M; ++m) {
    const size_t of = H.f(m, lo, 0), oc = H.c(m, lo, 0), nf = size_t(hi - lo) * (N + 1), nc = size_t(hi - lo) * N;
    auto dn = [&](std::vector<cd>& h, par::Array<cplx>& d, size_t o, size_t n) {
      par::download(reinterpret_cast<cplx*>(h.data()) + o, d.data() + o, n);
    };
    dn(H.Rr, D.Rr, of, nf); dn(H.Lr, D.Lr, of, nf); dn(H.Bz, D.Bz, of, nf);
    dn(H.Rp, D.Rp, oc, nc); dn(H.Lp, D.Lp, oc, nc); dn(H.Ez, D.Ez, oc, nc);
  }
}

namespace {
// copies of the half-cells [lo, hi) between host and device currents (same layout)
void moveCurrents(Currents& H, dev::CurrStore& D, int lo, int hi, bool up) {
  lo = std::max(lo, H.k0);
  hi = std::min(hi, H.k0 + H.nk);
  if (hi <= lo) return;
  if (!up) par::fence();
  const int N = H.N;
  auto mv = [&](std::vector<cd>& h, par::Array<cplx>& d, size_t o, size_t n) {
    cplx* hp = reinterpret_cast<cplx*>(h.data()) + o;
    if (up) par::upload(d.data() + o, hp, n); else par::download(hp, d.data() + o, n);
  };
  auto mvd = [&](std::vector<double>& h, par::Array<double>& d, size_t o, size_t n) {
    if (up) par::upload(d.data() + o, h.data() + o, n); else par::download(h.data() + o, d.data() + o, n);
  };
  for (int m = 0; m <= H.M; ++m) {
    const size_t nf = size_t(hi - lo) * (N + 1), nc = size_t(hi - lo) * N;
    mv(H.jr, D.jr, H.f(m, lo, 0), nf);
    mv(H.jp, D.jp, H.c(m, lo, 0), nc);
    mv(H.jz, D.jz, H.c(m, lo, 0), nc);
  }
  mvd(H.rho, D.rho, H.d(lo, 0), size_t(hi - lo) * N);
  mvd(H.rhoi, D.rhoi, H.d(lo, 0), size_t(hi - lo) * N);
}
}  // namespace

namespace {
dev::CurrStore& storeOf(EngineState& E, Engine::Curr w) {
  switch (w) {
    case Engine::C0B: return E.Cb[E.iold];
    case Engine::C0S: return E.Cs[E.iold];
    case Engine::C1B: return E.Cb[1 - E.iold];
    case Engine::C1S: return E.Cs[1 - E.iold];
    case Engine::AUX_H: return E.aux[0];
    default: return E.aux[1];
  }
}
// the auxiliary current arrays (allocated at their first use)
void needAux(EngineState& E, int M, int N) {
  if (E.auxReady) return;
  for (auto& A : E.aux) A.init(size_t(M + 1) * E.cnk * (N + 1), size_t(M + 1) * E.cnk * N, size_t(E.cnk) * N);
  E.auxReady = true;
}
}  // namespace

void Engine::putCurrents(Curr which, int lo, int hi, const Currents* host) {
  EngineState& E = *st;
  if (which >= AUX_H) needAux(E, sim.M, sim.g.N);
  Currents& H = host ? const_cast<Currents&>(*host)
                     : which == C0B ? sim.c0b : which == C0S ? sim.c0s : which == C1B ? sim.c1b : sim.c1s;
  moveCurrents(H, storeOf(E, which), lo, hi, true);
}

void Engine::getCurrents(Curr which, int lo, int hi, Currents* host) {
  EngineState& E = *st;
  if (which >= AUX_H) needAux(E, sim.M, sim.g.N);
  Currents& H = host ? *host : which == C0B ? sim.c0b : which == C0S ? sim.c0s : which == C1B ? sim.c1b : sim.c1s;
  moveCurrents(H, storeOf(E, which), lo, hi, false);
}

void Engine::zeroCurrents(Curr which, int lo, int hi) {
  EngineState& E = *st;
  if (which >= AUX_H) needAux(E, sim.M, sim.g.N);
  lo = std::max(lo, E.ck0);
  hi = std::min(hi, E.ck0 + E.cnk);
  if (hi <= lo) return;
  dev::CurrStore& D = storeOf(E, which);
  const dev::CurrV v = D.view(sim.M, sim.Nz, sim.g.N, E.ck0, E.cnk);
  const int N = sim.g.N;
  for (int m = 0; m <= sim.M; ++m) {
    par::zero(D.jr.data() + v.f(m, lo, 0), size_t(hi - lo) * (N + 1));
    par::zero(D.jp.data() + v.c(m, lo, 0), size_t(hi - lo) * N);
    par::zero(D.jz.data() + v.c(m, lo, 0), size_t(hi - lo) * N);
  }
  par::zero(D.rho.data() + v.d(lo, 0), size_t(hi - lo) * N);
  par::zero(D.rhoi.data() + v.d(lo, 0), size_t(hi - lo) * N);
}

void Engine::combineCurrents(Curr which, Curr src, int lo, int hi, bool add) {
  EngineState& E = *st;
  if (which >= AUX_H || src >= AUX_H) needAux(E, sim.M, sim.g.N);
  lo = std::max(lo, E.ck0);
  hi = std::min(hi, E.ck0 + E.cnk);
  if (hi <= lo) return;
  const dev::CurrV d = storeOf(E, which).view(sim.M, sim.Nz, sim.g.N, E.ck0, E.cnk);
  const dev::CurrV s = storeOf(E, src).view(sim.M, sim.Nz, sim.g.N, E.ck0, E.cnk);
  const int N = sim.g.N, nk = hi - lo;
  par::forN(long(sim.M + 1) * nk * (N + 1), GEM_LAMBDA(long idx) {
    const int i = int(idx % (N + 1));
    const long mk = idx / (N + 1);
    const int m = int(mk / nk), k = lo + int(mk % nk);
    const size_t f = d.f(m, k, i);
    d.jr[f] = add ? d.jr[f] + s.jr[f] : s.jr[f];
    if (i < N) {
      const size_t c = d.c(m, k, i);
      d.jp[c] = add ? d.jp[c] + s.jp[c] : s.jp[c];
      d.jz[c] = add ? d.jz[c] + s.jz[c] : s.jz[c];
    }
  });
}

void Engine::addCurrents(Curr which, const Currents& host, int lo, int hi) {
  EngineState& E = *st;
  needAux(E, sim.M, sim.g.N);
  moveCurrents(const_cast<Currents&>(host), E.aux[2], lo, hi, true);
  // aux[2] as the source (rho, rhoi added as well)
  lo = std::max(lo, E.ck0);
  hi = std::min(hi, E.ck0 + E.cnk);
  if (hi <= lo) return;
  const dev::CurrV d = storeOf(E, which).view(sim.M, sim.Nz, sim.g.N, E.ck0, E.cnk);
  const dev::CurrV s = E.aux[2].view(sim.M, sim.Nz, sim.g.N, E.ck0, E.cnk);
  const int N = sim.g.N, nk = hi - lo;
  par::forN(long(sim.M + 1) * nk * (N + 1), GEM_LAMBDA(long idx) {
    const int i = int(idx % (N + 1));
    const long mk = idx / (N + 1);
    const int m = int(mk / nk), k = lo + int(mk % nk);
    d.jr[d.f(m, k, i)] += s.jr[s.f(m, k, i)];
    if (i < N) {
      d.jp[d.c(m, k, i)] += s.jp[s.c(m, k, i)];
      d.jz[d.c(m, k, i)] += s.jz[s.c(m, k, i)];
      if (m == 0) {
        d.rho[d.d(k, i)] += s.rho[s.d(k, i)];
        d.rhoi[d.d(k, i)] += s.rhoi[s.d(k, i)];
      }
    }
  });
}

void Engine::filterCurrents(Curr which, int lo, int hi, int passes) {
  EngineState& E = *st;
  if (which >= AUX_H) needAux(E, sim.M, sim.g.N);
  lo = std::max(lo, E.ck0);
  hi = std::min(hi, E.ck0 + E.cnk);
  if (hi <= lo) return;
  dev::filterBeamDev(storeOf(E, which).view(sim.M, sim.Nz, sim.g.N, E.ck0, E.cnk), passes, lo, hi);
}

void Engine::getHalfJ(Curr which, int k, std::vector<cd>& jr, std::vector<cd>& jp) {
  EngineState& E = *st;
  if (which >= AUX_H) needAux(E, sim.M, sim.g.N);
  dev::CurrStore& D = storeOf(E, which);
  const dev::CurrV v = D.view(sim.M, sim.Nz, sim.g.N, E.ck0, E.cnk);
  const int N = sim.g.N;
  jr.resize(size_t(sim.M + 1) * (N + 1));
  jp.resize(size_t(sim.M + 1) * N);
  par::fence();
  for (int m = 0; m <= sim.M; ++m) {
    par::download(reinterpret_cast<cplx*>(jr.data()) + size_t(m) * (N + 1), D.jr.data() + v.f(m, k, 0), N + 1);
    par::download(reinterpret_cast<cplx*>(jp.data()) + size_t(m) * N, D.jp.data() + v.c(m, k, 0), N);
  }
}


void Engine::pushBeams(std::vector<Particle>& ps, double lowZ, double wMean, std::vector<char>& cont) {
  using namespace dev;
  EngineState& E = *st;
  // parameters of the current step (Simulation::beginStep has run on the host)
  E.P.Delta = sim.Delta;
  E.P.trapExtra = (sim.cfg.numerics.trap_advance - 1.0) * sim.Delta;
  E.P.trapGamma = sim.cfg.numerics.trap_gamma;
  E.P.trapGammaIon = sim.cfg.numerics.trap_gamma_ion;
  E.P.trapQmax = sim.trapMaxCharge();
  E.P.trapNmax = sim.cfg.numerics.trap_split_max;
  E.P.src = sim.src;
  E.P.rWall = sim.rWall;
  E.P.theta = sim.cfg.numerics.theta;  const Params P = E.P;
  const size_t n = ps.size();
  cont.assign(n, 0);
  if (n == 0) return;
  E.plist.reserve(n);
  E.pflag.reserve(n);
  par::upload(E.plist.data(), ps.data(), n);
  const int nsub = std::max(1, int(std::ceil(sim.Delta / sim.cfg.numerics.beam_dz_max)));
  const double dz = sim.Delta / nsub;
  const FieldsV fo = E.fview(E.iold), fn = E.fview(1 - E.iold);
  const FieldsV F = (wMean != 0.0) ? fn : fo;  // first push: fold; second push: (1 - w) fnew + w fold
  Particle* pl = E.plist.data();
  int* fl = E.pflag.data();
  par::forN(long(n), GEM_LAMBDA(long i) { fl[i] = pushBeamCont(P, F, pl[i], nsub, dz, lowZ, fo, wMean) ? 1 : 0; });
  par::fence();
  par::download(ps.data(), pl, n);
  std::vector<int> f(n);
  par::download(f.data(), fl, n);
  for (size_t i = 0; i < n; ++i) cont[i] = char(f[i]);
}

void Engine::depositBeams(const std::vector<Particle>& ps, Curr which) {
  using namespace dev;
  EngineState& E = *st;
  if (which >= AUX_H) needAux(E, sim.M, sim.g.N);
  // parameters of the current step (Simulation::beginStep has run on the host)
  E.P.Delta = sim.Delta;
  E.P.trapExtra = (sim.cfg.numerics.trap_advance - 1.0) * sim.Delta;
  E.P.trapGamma = sim.cfg.numerics.trap_gamma;
  E.P.trapGammaIon = sim.cfg.numerics.trap_gamma_ion;
  E.P.trapQmax = sim.trapMaxCharge();
  E.P.trapNmax = sim.cfg.numerics.trap_split_max;
  E.P.src = sim.src;
  E.P.theta = sim.cfg.numerics.theta;  const Params P = E.P;
  const size_t n = ps.size();
  if (n == 0) return;
  E.plist.reserve(n);
  par::upload(E.plist.data(), ps.data(), n);
  const CurrV C = storeOf(E, which).view(sim.M, sim.Nz, sim.g.N, E.ck0, E.cnk);
  const Particle* pl = E.plist.data();
  par::forN(long(n), GEM_LAMBDA(long i) { depositBeam(P, C, pl[i]); });
}
void Engine::swapLevels() { st->iold = 1 - st->iold; }

std::vector<Particle> Engine::trapped(size_t from) {
  EngineState& E = *st;
  E.pullCounters();
  const size_t n = size_t(E.hcnt[dev::C_TRAP]);
  std::vector<Particle> v(from < n ? n - from : 0);
  par::download(v.data(), E.trapList.data() + from, v.size());
  return v;
}

bool Engine::preAbsorber(int n, std::vector<cd>& out) {
  EngineState& E = *st;
  const size_t j = size_t(n - E.fn0);
  if (n < E.fn0 || j >= E.preHave.size() || !E.preHave[j]) return false;
  par::fence();
  out.resize(E.preW);
  par::download(reinterpret_cast<cplx*>(out.data()), E.preAbs.data() + j * E.preW, E.preW);
  return true;
}

void Engine::putPreAbsorber(int n, const std::vector<cd>& v) {
  EngineState& E = *st;
  const size_t j = size_t(n - E.fn0);
  if (n < E.fn0 || j >= E.preHave.size() || v.size() != E.preW) return;
  par::upload(E.preAbs.data() + j * E.preW, reinterpret_cast<const cplx*>(v.data()), E.preW);
  E.preHave[j] = 1;
}

void Engine::swapPreAbsorber() {
  using namespace dev;
  EngineState& E = *st;
  std::vector<int> idx;
  for (size_t j = 0; j < E.preHave.size(); ++j)
    if (E.preHave[j]) idx.push_back(E.fn0 + int(j));
  if (idx.empty()) return;
  E.preIdx.assign(idx.data(), idx.size());
  const int M = sim.M, N = sim.g.N, kF = E.preF, kC = E.preC, fn0 = E.fn0;
  const size_t pw = E.preW, pm = size_t(N + 1 - kF) + size_t(N - kC);
  const FieldsV fo = E.fview(E.iold);
  cplx* pre = E.preAbs.data();
  const int* id = E.preIdx.data();
  par::forN(long(idx.size()) * (M + 1) * (N + 1), GEM_LAMBDA(long q) {
    const int i = int(q % (N + 1));
    const long t = q / (N + 1);
    const int m = int(t % (M + 1)), nn = id[t / (M + 1)];
    cplx* pv = pre + size_t(nn - fn0) * pw + size_t(m) * pm;
    if (i >= kF) {
      const cplx x = pv[i - kF];
      pv[i - kF] = fo.Rr[fo.f(m, nn, i)];
      fo.Rr[fo.f(m, nn, i)] = x;
    }
    if (i < N && i >= kC) {
      const cplx x = pv[size_t(N + 1 - kF) + i - kC];
      pv[size_t(N + 1 - kF) + i - kC] = fo.Rp[fo.c(m, nn, i)];
      fo.Rp[fo.c(m, nn, i)] = x;
    }
  });
}

void Engine::dielJ(int n, std::vector<cd>& out) {
  EngineState& E = *st;
  const size_t npf = size_t(sim.M + 1) * (sim.g.N + 1), npc = size_t(sim.M + 1) * sim.g.N;
  std::vector<cplx> h(2 * (npf + npc));
  const int p = n & 1;
  const cplx* J = E.dielJ.data();
  par::download(h.data(), J + p * npf, npf);
  par::download(h.data() + npf, J + 2 * npf + p * npc, npc);
  par::download(h.data() + npf + npc, J + 2 * npf + 2 * npc + p * npf, npf);
  par::download(h.data() + 2 * npf + npc, J + 4 * npf + 2 * npc + p * npc, npc);
  out.resize(h.size());
  for (size_t i = 0; i < h.size(); ++i) out[i] = cd(h[i].re, h[i].im);
}

void Engine::marchBlock(const BlockMarch& bm) {
  using namespace dev;
  EngineState& E = *st;
  const int M = sim.M, N = sim.g.N;
  // parameters of the step (Simulation::beginStep has run on the host)
  E.P.Delta = sim.Delta;
  E.P.trapExtra = (sim.cfg.numerics.trap_advance - 1.0) * sim.Delta;
  E.P.trapGamma = sim.cfg.numerics.trap_gamma;
  E.P.trapGammaIon = sim.cfg.numerics.trap_gamma_ion;
  E.P.trapQmax = sim.trapMaxCharge();
  E.P.trapNmax = sim.cfg.numerics.trap_split_max;
  E.P.src = sim.src;
  E.P.rWall = sim.rWall;
  E.P.theta = sim.cfg.numerics.theta;
  if (sim.solver.version() != E.triVersion) E.uploadMatrices(sim.solver, M);
  E.uploadDiel(sim.solver, M);
  E.prof.start();
  extendWall();
  E.Cs[1 - E.iold].zero();
  par::zero(E.freed.data(), E.freed.capacity());
  // streaming particles (received, fresh, waiting) and the room for freed electrons
  const size_t ns = sim.stream.size();
  long bornCap = 0;
  for (const Particle& p : sim.stream)
    if (isIon(p.sp) && p.sp != SPECIES_TRAPPED_ION) {
      const auto& I = sim.cfg.ions[ionIndex(p.sp)];
      if (I.ionization) bornCap += std::max(0, I.Zmax - p.Zi);
    }
  const long streamCap = long(ns) + bornCap + 1;
  E.stream.reserve(streamCap);
  if (sim.cfg.numerics.iterations > 1) E.backup.reserve(streamCap);
  E.born.reserve(bornCap + 1);
  E.pnext.reserve(streamCap);
  E.trapList.reserve(streamCap + trapSplitExtra(sim, ns, 0));
  par::upload(E.stream.data(), sim.stream.data(), ns);
  E.hcnt[C_STREAM] = int(ns);
  E.hcnt[C_BORN] = 0;
  E.hcnt[C_PNEXT] = 0;
  E.hcnt[C_TRAP] = 0;
  E.pushCounters();
  // predictions: at slice a (rank behind), and the front rank's at slice b (start of the R correction)
  const size_t npf = size_t(M + 1) * (N + 1), npc = size_t(M + 1) * N;
  const cplx *belowR = nullptr, *belowP = nullptr;
  if (bm.predBelowR) {
    E.belowR.assign(reinterpret_cast<const cplx*>(bm.predBelowR->data()), npf);
    E.belowP.assign(reinterpret_cast<const cplx*>(bm.predBelowP->data()), npc);
    belowR = E.belowR.data();
    belowP = E.belowP.data();
  }
  if (bm.predFrontR) {
    par::upload(E.pred[1 - E.ip].data(), reinterpret_cast<const cplx*>(bm.predFrontR->data()), npf);
    par::upload(E.predP[1 - E.ip].data(), reinterpret_cast<const cplx*>(bm.predFrontP->data()), npc);
  } else {
    par::zero(E.pred[1 - E.ip].data(), npf);
    par::zero(E.predP[1 - E.ip].data(), npc);
  }
  // absorber: incident field of the layer (prepared by the host), values before it (beam_field = mean)
  if (sim.hasIncident) {
    E.incF.assign(reinterpret_cast<const cplx*>(sim.incF.data()), sim.incF.size());
    E.incC.assign(reinterpret_cast<const cplx*>(sim.incC.data()), sim.incC.size());
  }
  const bool keep = bm.iF + bm.iC <= 2 * N;
  if (keep) {
    E.preF = bm.iF;
    E.preC = bm.iC;
    E.preW = size_t(M + 1) * (size_t(N + 1 - bm.iF) + size_t(N - bm.iC));
    E.preAbs.reserve(size_t(E.fns) * E.preW);
    E.preHave.assign(size_t(E.fns), 0);
  }
  MarchSpec ms{bm.b - 1, bm.a, bm.s1, streamCap, bornCap, &bm, belowR, belowP};
  if (bm.dFrontR && sim.cfg.numerics.predictor == 1) {
    E.frontDR.assign(reinterpret_cast<const cplx*>(bm.dFrontR->data()), npf);
    E.frontDP.assign(reinterpret_cast<const cplx*>(bm.dFrontP->data()), npc);
    ms.frontDR = E.frontDR.data();
    ms.frontDP = E.frontDP.data();
  }
  if (sim.bound.on) {  // the host set the densities and the atoms at slice b (PipelineRun::step)
    E.sim_bound_sp = sim.cfg.bound.ionIndex;
    E.uploadBound(sim.bound, M, N);
  }
  march(ms);
  if (sim.bound.on) {  // the atoms at slice a for the rear rank, diagnostics of the rear of the window
    E.downloadBound(sim.bound);
    if (bm.a == 0) sim.bound.diagRear(sim.bound.st1);
  }
  if (bm.absorbFirst) absorbSlices(bm.a, bm.a + 1, bm.s1, keep);
  // results for the host
  E.pullCounters();
  std::vector<Particle> all(size_t(E.hcnt[C_STREAM]));
  par::download(all.data(), E.stream.data(), all.size());
  sim.stream.clear();
  for (const Particle& p : all)
    if (p.status == 0 || p.status == WAITING) sim.stream.push_back(p);
  sim.pendingNext.resize(size_t(E.hcnt[C_PNEXT]));
  par::download(sim.pendingNext.data(), E.pnext.data(), sim.pendingNext.size());
  par::download(reinterpret_cast<cplx*>(sim.predRprev.data()), E.pred[1 - E.ip].data(), npf);
  par::download(reinterpret_cast<cplx*>(sim.predPprev.data()), E.predP[1 - E.ip].data(), npc);
  if (!sim.freedCharge.empty()) par::download(sim.freedCharge.data(), E.freed.data(), sim.freedCharge.size());
}
// the wall moved outwards past faces: the field at the old wall continues into the opened annulus of level s^0
// (Simulation::extendWall)
void Engine::extendWall() {
  if (sim.wallFrom < 0) return;
  EngineState& E = *st;
  const dev::FieldsV fo = E.fview(E.iold);
  const int K0 = sim.wallFrom, K1 = sim.solver.wallK(), ns = fo.ns;
  par::forN(long(sim.M + 1) * ns, GEM_LAMBDA(long col) {
    const int m = int(col / ns), n = fo.n0 + int(col % ns);
    for (int i = K0 + 1; i <= K1; ++i) {
      fo.Rr[fo.f(m, n, i)] = fo.Rr[fo.f(m, n, K0)];
      fo.Lr[fo.f(m, n, i)] = fo.Lr[fo.f(m, n, K0)];
      fo.Bz[fo.f(m, n, i)] = fo.Bz[fo.f(m, n, K0)];
      fo.Ez[fo.c(m, n, i)] = fo.Ez[fo.c(m, n, K0)];
    }
  });
  par::fence();
}

// ----------------------------------------------------------------------------
void Engine::downloadFull() {
  download();
  EngineState& E = *st;
  auto dn = [](std::vector<cd>& h, par::Array<cplx>& d) {
    par::download(reinterpret_cast<cplx*>(h.data()), d.data(), h.size());
  };
  dn(sim.c0b.jr, E.Cb[E.iold].jr); dn(sim.c0b.jp, E.Cb[E.iold].jp); dn(sim.c0b.jz, E.Cb[E.iold].jz);
  dn(sim.c0s.jr, E.Cs[E.iold].jr); dn(sim.c0s.jp, E.Cs[E.iold].jp); dn(sim.c0s.jz, E.Cs[E.iold].jz);
  sim.pendingNext.resize(size_t(E.nPprev));
  par::download(sim.pendingNext.data(), E.pprev.data(), sim.pendingNext.size());
}

// ----------------------------------------------------------------------------
void Engine::download() {
  EngineState& E = *st;
  E.prof.start();
  par::fence();
  dev::FieldStore& Fo = E.F[E.iold];
  auto dn = [](std::vector<cd>& h, par::Array<cplx>& d) {
    par::download(reinterpret_cast<cplx*>(h.data()), d.data(), h.size());
  };
  dn(sim.fold.Rr, Fo.Rr); dn(sim.fold.Lr, Fo.Lr); dn(sim.fold.Bz, Fo.Bz);
  dn(sim.fold.Rp, Fo.Rp); dn(sim.fold.Lp, Fo.Lp); dn(sim.fold.Ez, Fo.Ez);
  par::download(sim.c0b.rho.data(), E.Cb[E.iold].rho.data(), E.nd);
  par::download(sim.c0b.rhoi.data(), E.Cb[E.iold].rhoi.data(), E.nd);
  par::download(sim.c0s.rho.data(), E.Cs[E.iold].rho.data(), E.nd);
  par::download(sim.c0s.rhoi.data(), E.Cs[E.iold].rhoi.data(), E.nd);
  sim.beam.resize(size_t(E.nBeam));
  par::download(sim.beam.data(), E.beam.data(), sim.beam.size());
  std::vector<double> ex(E.exitSt.capacity());
  par::download(ex.data(), E.exitSt.data(), ex.size());
  for (size_t s = 0; s < sim.exitStates.size(); ++s)
    for (size_t z = 0; z < sim.exitStates[s].size(); ++z) sim.exitStates[s][z] = ex[s * E.zStride + z];
  if (!sim.freedCharge.empty()) par::download(sim.freedCharge.data(), E.freed.data(), sim.freedCharge.size());
  unsigned long long lc[dev::L_COUNT];
  par::download(lc, E.lcnt.data(), dev::L_COUNT);
  sim.n_restreamed = long(lc[dev::L_RESTREAM]);
  sim.n_trapped_total = long(lc[dev::L_TRAPPED]);
  sim.n_restreamed_trapped = long(lc[dev::L_RESTREAM_TRAPPED]);
  E.prof.stop(Profile::DOWNLOAD);
}

}  // namespace gem
