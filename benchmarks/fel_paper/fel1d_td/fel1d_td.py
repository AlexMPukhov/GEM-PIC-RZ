"""1D time-dependent FEL amplifier in a planar undulator: does period averaging fail for short bunches?
(FEL paper, Sec. VI B and Fig. 5.)

Galilean variables as in GEM-PIC: s = z (a level is the plane z = s), zeta = z - c t. The forward field does not
move in zeta; the electrons slip back, d zeta/ds = 1 - 1/beta_z. Backward field dropped. Cold beam, uniform over
the area A (1D).

Three models, which switch off one approximation at a time:
  avg_env   averaged electron motion (mean beta_z with 1 + K^2/2, coupling K[JJ]/2 to the ponderomotive phase
            theta = k_r zeta + k_u s) and a field envelope A(zeta) at k_r on cells of one lambda_r: the 1D
            time-dependent equations of the averaged codes (GENESIS-like slices, but with continuous slippage).
  unavg_env unaveraged motion (beta_x = K cos(k_u s)/gamma, figure-eight beta_z), the same envelope field:
            isolates the period averaging of the electron motion.
  unavg_car unaveraged motion and the carrier-resolved real field E_x(zeta) on a grid of lambda_r/ncar (no
            envelope): the 1D analogue of GEM-PIC and of the unaveraged, non-SVEA 1D model of McNeil & Robb (2002).
Field (all models): dE_x/ds = -(Z0/2) j_x(zeta), j_x = q n c beta_x/beta_z (current through the plane z = s).
Envelope E_x = Re[A e^{i k_r zeta}]: dA/ds = Z0 e c <n (beta_x/beta_z) e^{-i k_r zeta}>_cell
(averaged: (K[JJ]/2 gamma) e^{-i theta}).  Integrator: RK2 (midpoint), spp steps per period.
"""
import numpy as np
from scipy.special import j0, j1

e, me, c, eps0 = 1.602176634e-19, 9.1093837015e-31, 2.99792458e8, 8.8541878128e-12
Z0 = 1.0 / (eps0 * c)
IA = 4 * np.pi * eps0 * me * c**3 / e
q_mc2 = e / (me * c**2)


def JJ(K):
    xi = K**2 / (4 + 2 * K**2)
    return j0(xi) - j1(xi)


def current_for_rho(rho, gamma0, area, K, lambda_u):
    """inverse of the 1D Pierce parameter of fel1d.rho_1d"""
    ku = 2 * np.pi / lambda_u
    return rho**3 * 16 * IA * gamma0**3 * area * ku**2 / (K**2 * JJ(K)**2 * 2 * np.pi)


def run(model, rho, lb_lr, nper, gamma0=1000.0, K=1.5, lambda_u=0.01, area=2 * np.pi * 1e-10,
        seed_frac=1e-4, edge_lr=4.0, nb=8, beamlets_per_lr=8, spp=96, ncar=32, margin_lr=10, out_every=8):
    """lb_lr: flat-top length in lambda_r, sin^2 edges of edge_lr each; nper: undulator periods.
    Seed: uniform field over the window, power seed_frac * rho * P_b.
    Returns s, eff (field energy gained / beam energy of the whole bunch), err (energy balance), Ppk (peak power / rho P_b)."""
    ku = 2 * np.pi / lambda_u
    lr = lambda_u * (1 + K**2 / 2) / (2 * gamma0**2)
    kr = 2 * np.pi / lr
    I = current_for_rho(rho, gamma0, area, K, lambda_u)
    n0 = I / (e * c * area)
    Pb = gamma0 * me * c**2 / e * I
    Lg1d = lambda_u / (4 * np.pi * np.sqrt(3) * rho)
    nlr = int(margin_lr + lb_lr + 2 * edge_lr + int(np.ceil(nper * 1.05)) + margin_lr)   # window in lambda_r
    W = nlr * lr
    head = W - margin_lr * lr
    # quiet beamlets: nb particles over one lambda_r around each beamlet centre
    nbl = int(np.ceil((lb_lr + 2 * edge_lr) * beamlets_per_lr))
    zc = head - (np.arange(nbl) + 0.5) / beamlets_per_lr * lr
    zeta = (zc[:, None] + (np.arange(nb)[None, :] - (nb - 1) / 2) * lr / nb).ravel()
    xi = np.repeat((head - zc) / lr, nb)                       # distance of the beamlet from the head, lambda_r
    prof = np.ones_like(xi)
    m = xi < edge_lr
    prof[m] = np.sin(0.5 * np.pi * xi[m] / edge_lr)**2
    m = xi > edge_lr + lb_lr
    prof[m] = np.sin(0.5 * np.pi * np.clip(2 * edge_lr + lb_lr - xi[m], 0, None) / edge_lr)**2
    w = n0 * prof * lr / (beamlets_per_lr * nb)                # electrons per area per macroparticle
    keep = w > 0
    zeta, w = zeta[keep], w[keep]
    g = np.full(zeta.size, gamma0)
    A_seed = np.sqrt(2 * Z0 * seed_frac * rho * Pb / area)
    envelope = model in ("avg_env", "unavg_env")
    averaged = model == "avg_env"
    if envelope:
        nc, dx = nlr, lr
        xg = (np.arange(nc) + 0.5) * dx
        F = np.full(nc, A_seed + 0j)
    else:
        nc = nlr * ncar
        dx = lr / ncar
        xg = (np.arange(nc) + 0.5) * dx
        F = A_seed * np.cos(kr * xg)
    JJK2 = K * JJ(K) / 2

    def gather(F, zt):
        if envelope:
            return np.interp(zt, xg, F.real) + 1j * np.interp(zt, xg, F.imag)
        return np.interp(zt, xg, F)

    def deriv(s, g, zt, F):
        if averaged:
            bz = np.sqrt(1 - (1 + K**2 / 2) / g**2)
            th = kr * zt + ku * s
            dg = -q_mc2 * JJK2 / g * np.real(gather(F, zt) * np.exp(1j * th))
            src = JJK2 / g * np.exp(-1j * th)
        else:
            cz = np.cos(ku * s)
            bz = np.sqrt(1 - (1 + (K * cz)**2) / g**2)
            bxz = K * cz / (g * bz)
            Ex = np.real(gather(F, zt) * np.exp(1j * kr * zt)) if envelope else gather(F, zt)
            dg = -q_mc2 * bxz * Ex
            src = bxz * np.exp(-1j * kr * zt) if envelope else bxz
        dzt = 1 - 1 / bz
        if envelope:
            idx = np.clip((zt / lr).astype(int), 0, nc - 1)
            dF = Z0 * e * c * (np.bincount(idx, w * src.real, nc) + 1j * np.bincount(idx, w * src.imag, nc)) / lr
        else:
            u = zt / dx - 0.5
            i0 = np.floor(u).astype(int)
            f = u - i0
            dF = 0.5 * Z0 * e * c * (np.bincount(np.clip(i0, 0, nc - 1), w * src * (1 - f), nc) +
                                     np.bincount(np.clip(i0 + 1, 0, nc - 1), w * src * f, nc)) / dx
        return dg, dzt, dF

    def field_energy(F):   # (1/(Z0 c)) int <E^2> dzeta = field energy per area
        if envelope:
            return np.sum(np.abs(F)**2) * dx / (2 * Z0 * c)
        return np.sum(F**2) * dx / (Z0 * c)

    def envelope_of(F):
        if envelope:
            return F
        a = (F * np.exp(-1j * kr * xg)).reshape(-1, ncar)
        return 2 * a.mean(axis=1)

    U0 = field_energy(F)
    Ub = np.sum(w) * gamma0 * me * c**2          # beam energy per area of the whole bunch (edges included)
    ds = lambda_u / spp
    nst = int(round(nper * spp))
    S, EFF, PP, ERR = [], [], [], []
    s = 0.0
    for it in range(nst + 1):
        if it % out_every == 0 or it == nst:
            S.append(s)
            EFF.append((field_energy(F) - U0) / Ub)
            ERR.append(EFF[-1] + np.sum(w * (g - gamma0)) * me * c**2 / Ub)   # energy balance error
            PP.append(np.max(np.abs(envelope_of(F))**2) * area / (2 * Z0) / (rho * Pb))
        if it == nst:
            break
        k1 = deriv(s, g, zeta, F)
        k2 = deriv(s + 0.5 * ds, g + 0.5 * ds * k1[0], zeta + 0.5 * ds * k1[1], F + 0.5 * ds * k1[2])
        g, zeta, F = g + ds * k2[0], zeta + ds * k2[1], F + ds * k2[2]
        s += ds
    return dict(s=np.array(S), eff=np.array(EFF), err=np.array(ERR), Ppk=np.array(PP), lr=lr, Lg1d=Lg1d, rho=rho, lb=lb_lr,
                model=model, I=I, slip_per_Lg=Lg1d / lambda_u, A_final=np.abs(envelope_of(F))**2 * area / (2 * Z0))
