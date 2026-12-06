#!/usr/bin/env python3
"""Pion decay with products (tests/pion_decay.sh): the run of tests/pion_decay.deck against the two-body kinematics
of pi -> mu nu and the exponential decay law.
  usage: pion_decay.py <output dir>
For every pion bunch (name, kinetic energy [MeV], c tau [mm]) and its muons (<name>_mu):
  - macroparticles: n_pi + n_mu = N at every output step; the pions keep their weight; the charge of pions + muons
    is the initial one up to the decay of the muons themselves (weight loss, < z / (beta gamma c tau_mu))
  - n_pi(z) = N exp(-z / (beta gamma c tau)) within 4 sigma of the binomial distribution, at every output step
  - every muon: gamma_pi (E_mu - beta_pi p_z) = E* = (m_pi^2 + m_mu^2) / (2 m_pi) (the pions fly along z), i.e.
    |p*| = 29.792 MeV/c in the pion frame, to 1e-9
  - spectrum in the lab: flat between gamma (E* - beta p*) and gamma (E* + beta p*): edges, mean, variance and the
    Kolmogorov-Smirnov distance to the uniform distribution; cos(theta*) uniform, azimuth uniform
  - angle: all muons inside theta_max = asin(p* / (m_mu beta gamma)), and the largest angle found close to it
    (the distribution piles up there)
"""
import glob
import sys

import h5py
import numpy as np

MPI, MMU = 139.57039, 105.6583755
ES = (MPI**2 + MMU**2) / (2 * MPI)
PS = (MPI**2 - MMU**2) / (2 * MPI)
CTAU_MU = 658.63838e3  # mm
out = sys.argv[1]
bunches = [("fast", 500.0, 40e-12 * 299792458e3), ("hard", 2000.0, 10e-12 * 299792458e3), ("real", 500.0, 7804.5)]
ok = True


def check(label, cond, text):
    global ok
    print(f"  {label}: {text}  {'ok' if cond else 'FAILED'}")
    ok = ok and cond


rows = {}
for ln in open(f"{out}/bunches.txt"):
    if ln.startswith("#"):
        continue
    c = ln.split()
    rows.setdefault(c[2], []).append((float(c[1]), int(c[3]), float(c[4])))
fn = sorted(glob.glob(f"{out}/data_*.h5"))[-1]
with h5py.File(fn) as f:
    p = f["/particles/beam"]
    P = {k: p[k][()] for k in ("ux", "uy", "uz", "species", "charge")}
print(f"  p* = {PS:.4f} MeV/c, E* = {ES:.4f} MeV; particles from {fn.split('/')[-1]}")
nb = len(bunches)
for b, (name, ekin, ctau) in enumerate(bunches):
    g = 1 + ekin / MPI
    bg = np.sqrt(g * g - 1)
    beta = bg / g
    L = bg * ctau
    pi, mu = rows[name], rows[name + "_mu"]
    N = pi[0][1]
    assert mu[0][1] == 0 and len(pi) == len(mu)
    # macroparticles and charge
    check(f"{name}: n_pi + n_mu = {N} at all {len(pi)} output steps", all(a[1] + m[1] + e[1] == N for a, m, e in zip(pi, mu, rows[name + "_mu_e"])),
          f"at the end {pi[-1][1]} + {mu[-1][1]}")
    # weights from the particle file: the pions keep theirs, a muon has that of its pion less its own decay
    qp, qm = np.abs(P["charge"][P["species"] == b]), np.abs(P["charge"][P["species"] == nb + b])
    q0 = qp.max()
    check(f"{name}: weight of the pion macroparticles unchanged", (qp.max() - qp.min()) <= 1e-12 * q0,
          f"spread {(qp.max() - qp.min()) / q0:.1e}")
    bound = pi[-1][0] / (np.sqrt((g * (ES - beta * PS) / MMU) ** 2 - 1) * CTAU_MU)
    loss = 1 - qm.min() / q0 if len(qm) else 0.0
    check(f"{name}: weight of a muon = weight of its pion less the muon's own decay",
          len(qm) == 0 or (qm.max() <= q0 * (1 + 1e-12) and loss < bound),
          f"largest loss {loss:.2e} (bound z / (beta gamma c tau_mu) = {bound:.2e})")
    # decay law
    worst = 0.0
    for z, n, _ in pi:
        pr = np.exp(-z / L)
        sg = np.sqrt(N * pr * (1 - pr))
        if sg > 0:
            worst = max(worst, abs(n - N * pr) / sg)
    z, n, _ = pi[-1]
    check(f"{name}: n_pi(z) against N exp(-z / {L:.5g} mm)", worst < 4.0,
          f"at {z:g} mm {n} (expected {N * np.exp(-z / L):.1f}), largest deviation {worst:.2f} sigma")
    # the muons of this bunch at the end
    s = P["species"] == nb + b
    ux, uy, uz = P["ux"][s], P["uy"][s], P["uz"][s]
    n = len(ux)
    check(f"{name}: muons in the particle file", n == mu[-1][1], f"{n}")
    E = np.sqrt(1 + ux**2 + uy**2 + uz**2) * MMU
    pz, pt = uz * MMU, np.hypot(ux, uy) * MMU
    es = g * (E - beta * pz)
    check(f"{name}: energy of every muon in the pion frame", np.abs(es / ES - 1).max() < 1e-9,
          f"gamma (E - beta p_z) = E* within {np.abs(es / ES - 1).max():.1e}")
    cs = g * (pz - beta * E) / PS  # cos(theta*)
    pstar = np.sqrt((g * (pz - beta * E)) ** 2 + pt**2)
    check(f"{name}: |p*|", np.abs(pstar / PS - 1).max() < 1e-7, f"{pstar.mean():.5f} MeV/c within {np.abs(pstar / PS - 1).max():.1e}")
    if n < 200:
        continue
    lo, hi = g * (ES - beta * PS), g * (ES + beta * PS)
    T = E - MMU
    check(f"{name}: spectrum edges [{lo - MMU:.2f}, {hi - MMU:.2f}] MeV",
          E.min() >= lo * (1 - 1e-9) and E.max() <= hi * (1 + 1e-9) and E.min() - lo < 0.01 * (hi - lo) and hi - E.max() < 0.01 * (hi - lo),
          f"found [{T.min():.2f}, {T.max():.2f}] MeV")
    em, sm = 0.5 * (lo + hi), (hi - lo) / np.sqrt(12 * n)
    check(f"{name}: mean muon energy gamma E* - m_mu = {em - MMU:.2f} MeV", abs(E.mean() - em) < 4 * sm,
          f"{E.mean() - MMU:.2f} MeV ({(E.mean() - em) / sm:+.2f} sigma)")
    rms, rref = E.std(), (hi - lo) / np.sqrt(12)
    check(f"{name}: rms width of the flat spectrum {rref:.2f} MeV", abs(rms / rref - 1) < 4 * np.sqrt(0.2 / n) * 2,
          f"{rms:.2f} MeV")
    u = np.sort((E - lo) / (hi - lo))
    D = max(np.abs(u - np.arange(1, n + 1) / n).max(), np.abs(u - np.arange(n) / n).max())
    check(f"{name}: flat spectrum, Kolmogorov-Smirnov distance", D * np.sqrt(n) < 1.63, f"D sqrt(n) = {D * np.sqrt(n):.2f} (1 % level 1.63), n = {n}")
    check(f"{name}: <cos theta*> = 0", abs(cs.mean()) < 4 / np.sqrt(3 * n), f"{cs.mean():+.4f}")
    ph = np.arctan2(uy, ux)
    check(f"{name}: azimuth isotropic", np.hypot(np.cos(ph).mean(), np.sin(ph).mean()) < 4 / np.sqrt(2 * n) * np.sqrt(2),
          f"|<exp(i phi)>| = {np.hypot(np.cos(ph).mean(), np.sin(ph).mean()):.4f}")
    th = np.arctan2(pt, pz)
    tmax = np.arcsin(PS / (MMU * bg))
    check(f"{name}: largest angle asin(p* / (m_mu beta gamma)) = {tmax * 1e3:.3f} mrad",
          th.max() <= tmax * (1 + 1e-9) and th.max() > 0.999 * tmax, f"{th.max() * 1e3:.3f} mrad")
    check(f"{name}: <p_T> = pi p* / 4 = {np.pi * PS / 4:.3f} MeV/c", abs(pt.mean() / (np.pi * PS / 4) - 1) < 4 * 0.29 / np.sqrt(n),
          f"{pt.mean():.3f} MeV/c")
sys.exit(0 if ok else 1)
