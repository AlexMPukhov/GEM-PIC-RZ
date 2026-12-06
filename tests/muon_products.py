#!/usr/bin/env python3
"""Muon decay with products and the chain pi -> mu -> e (tests/pion_decay.sh): the run of tests/muon_products.deck
against the Michel spectrum, the boost and the decay laws.
  usage: muon_products.py <output dir> <log of the run>
mu (gamma 5.732) and slow (gamma 2), lifetime 4 ps:
  - n_mu(z) = N exp(-z / (beta gamma c tau)) within 4 sigma at every output step
  - electrons with v_z >= 0.8 c in the beam list against (N - n_mu) (1 - f), f = 0.9 (1 - beta) / (1 - 0.8 beta)
    (massless electron, isotropic decay: cos theta* < (0.8 - beta) / (1 - 0.8 beta) comes out slower than 0.8 c)
  - every electron boosted back to the muon frame: x = 2 p* / m_mu <= 1; for the sample cos theta* > c0 + 0.02
    (not touched by the cut): x against the Michel distribution F(x) = x^3 (2 - x) (Kolmogorov-Smirnov), mean energy
    (7/20) m_mu = 36.98 MeV, cos theta* uniform
  - lab energy of that sample against the boosted Michel distribution (quadrature over the angle)
chain (pi- 2 GeV, 1 ps; muons 2 ps): n_pi, n_mu at every step and the electrons with v_z >= 0.8 c at the end against
  the Bateman populations, averaged over the flat muon spectrum.
All bunches: macroparticles in the beam list + returned to streaming (last line of the log) = loaded.
"""
import glob
import re
import sys

import h5py
import numpy as np

MPI, MMU, ME = 139.57039, 105.6583755, 0.51099895
C = 299792458e3  # mm/s
out, log = sys.argv[1], sys.argv[2]
ok = True


def check(label, cond, text):
    global ok
    print(f"  {label}: {text}  {'ok' if cond else 'FAILED'}")
    ok = ok and cond


def ks(u, n):
    u = np.sort(u)
    return max(np.abs(u - np.arange(1, n + 1) / n).max(), np.abs(u - np.arange(n) / n).max()) * np.sqrt(n)


rows, order = {}, []
for ln in open(f"{out}/bunches.txt"):
    if ln.startswith("#"):
        continue
    c = ln.split()
    if c[2] not in rows:
        order.append(c[2])
    rows.setdefault(c[2], []).append((float(c[1]), int(c[3])))
fn = sorted(glob.glob(f"{out}/data_*.h5"))[-1]
with h5py.File(fn) as f:
    p = f["/particles/beam"]
    P = {k: p[k][()] for k in ("ux", "uy", "uz", "species")}
zend = rows["mu"][-1][0]


def electrons(name):
    s = P["species"] == order.index(name)
    ux, uy, uz = P["ux"][s], P["uy"][s], P["uz"][s]
    g = np.sqrt(1 + ux**2 + uy**2 + uz**2)
    return g * ME, uz * ME, np.hypot(ux, uy) * ME, uz / g


for name, g, tau in (("mu", 1 + 500.0 / MMU, 4e-12), ("slow", 2.0, 4e-12)):
    bg = np.sqrt(g * g - 1)
    beta = bg / g
    L = bg * C * tau
    mu = rows[name]
    N = mu[0][1]
    worst = max(abs(n - N * np.exp(-z / L)) / np.sqrt(N * np.exp(-z / L) * (1 - np.exp(-z / L)) + 1e-30) for z, n in mu[1:])
    check(f"{name}: n_mu(z) against N exp(-z / {L:.4g} mm)", worst < 4,
          f"at {zend:g} mm {mu[-1][1]} (expected {N * np.exp(-zend / L):.1f}), largest deviation {worst:.2f} sigma")
    E, pz, pt, vz = electrons(name + "_e")
    c0 = (0.8 - beta) / (1 - 0.8 * beta)
    fs = 0.5 * (1 + c0)
    ndec, nfast = N - mu[-1][1], int((vz >= 0.8).sum())
    sg = np.sqrt(ndec * fs * (1 - fs))
    check(f"{name}: electrons with v_z >= 0.8 c, (N - n_mu) (1 - f), f = {fs:.4f}", abs(nfast - ndec * (1 - fs)) < 4 * sg,
          f"{nfast} of {ndec} decays (expected {ndec * (1 - fs):.1f}, {(nfast - ndec * (1 - fs)) / sg:+.2f} sigma)")
    es, pzs = g * (E - beta * pz), g * (pz - beta * E)
    ps = np.sqrt(pzs**2 + pt**2)
    x, cs = 2 * ps / MMU, pzs / ps
    check(f"{name}: x = 2 p* / m_mu <= 1 for all {len(x)} electrons", x.max() <= 1 + 1e-9 and x.min() >= 0, f"range [{x.min():.4f}, {x.max():.6f}]")
    check(f"{name}: slowest electron direction in the muon frame", cs[vz >= 0.8].min() > c0 - 0.02,
          f"cos theta* >= {cs[vz >= 0.8].min():.4f} for v_z >= 0.8 c (massless: {c0:.4f})")
    s = cs > c0 + 0.02
    n = int(s.sum())
    d = ks(x[s] ** 3 * (2 - x[s]), n)
    check(f"{name}: Michel spectrum, Kolmogorov-Smirnov distance to F(x) = x^3 (2 - x)", d < 1.63, f"D sqrt(n) = {d:.2f} (1 % level 1.63), n = {n}")
    em, sm = 0.35 * MMU, 0.2082 * 0.5 * MMU / np.sqrt(n)
    check(f"{name}: mean electron energy in the muon frame, (7/20) m_mu = {em:.3f} MeV", abs(es[s].mean() - em) < 4 * sm,
          f"{es[s].mean():.3f} MeV ({(es[s].mean() - em) / sm:+.2f} sigma)")
    d = ks((cs[s] - (c0 + 0.02)) / (1 - c0 - 0.02), n)
    check(f"{name}: isotropic in the muon frame (cos theta* uniform)", d < 1.63, f"D sqrt(n) = {d:.2f}")
    # lab energy against the boosted Michel distribution: E = gamma (m_mu / 2) x (1 + beta c), c uniform on (c1, 1)
    cq = c0 + 0.02 + (1 - c0 - 0.02) * (np.arange(4000) + 0.5) / 4000
    xe = np.empty(n)
    Es = np.sort(E[s])
    for i in range(0, n, 2000):
        xx = np.minimum(1.0, 2 * Es[i:i + 2000, None] / (g * MMU * (1 + beta * cq[None, :])))
        xe[i:i + 2000] = (xx**3 * (2 - xx)).mean(axis=1)
    d = max(np.abs(xe - np.arange(1, n + 1) / n).max(), np.abs(xe - np.arange(n) / n).max()) * np.sqrt(n)
    elab = g * 0.35 * MMU * (1 + beta * 0.5 * (1 + c0 + 0.02))
    check(f"{name}: lab spectrum against the boosted Michel distribution", d < 1.63,
          f"D sqrt(n) = {d:.2f}; mean {Es.mean():.2f} MeV (expected {elab:.2f}), largest {Es.max():.2f} MeV (gamma (1 + beta) m_mu / 2 = {g * (1 + beta) * MMU / 2:.2f})")

# chain pi -> mu -> e: Bateman populations averaged over the flat muon spectrum
g = 1 + 2000.0 / MPI
bg = np.sqrt(g * g - 1)
beta = bg / g
ES, PS = (MPI**2 + MMU**2) / (2 * MPI), (MPI**2 - MMU**2) / (2 * MPI)
lp = 1 / (bg * C * 1e-12)
gm = g * (ES + beta * PS * (2 * (np.arange(4000) + 0.5) / 4000 - 1)) / MMU
bgm = np.sqrt(gm**2 - 1)
lm = 1 / (bgm * C * 2e-12)
pi, mu = rows["chain"], rows["chain_mu"]
N = pi[0][1]


def bateman(z):
    ppi = np.exp(-lp * z)
    pmu = lp / (lm - lp) * (np.exp(-lp * z) - np.exp(-lm * z))
    return ppi, pmu


wp = wm = 0.0
for (z, n1), (_, n2) in zip(pi[1:], mu[1:]):
    ppi, pmu = bateman(z)
    wp = max(wp, abs(n1 - N * ppi) / np.sqrt(N * ppi * (1 - ppi)))
    wm = max(wm, abs(n2 - N * pmu.mean()) / np.sqrt(N * pmu.mean() * (1 - pmu.mean())))
ppi, pmu = bateman(zend)
check("chain: n_pi(z), exponential law", wp < 4, f"at {zend:g} mm {pi[-1][1]} (expected {N * ppi:.1f}), largest deviation {wp:.2f} sigma")
check("chain: n_mu(z), Bateman", wm < 4, f"at {zend:g} mm {mu[-1][1]} (expected {N * pmu.mean():.1f}), largest deviation {wm:.2f} sigma")
E, pz, pt, vz = electrons("chain_mu_e")
fsl = 0.9 * (1 - bgm / gm) / (1 - 0.8 * bgm / gm)
pe = ((1 - ppi - pmu) * (1 - fsl)).mean()
nfast = int((vz >= 0.8).sum())
sg = np.sqrt(N * pe * (1 - pe))
check("chain: electrons with v_z >= 0.8 c at the end, Bateman x (1 - f)", abs(nfast - N * pe) < 4 * sg,
      f"{nfast} (expected {N * pe:.1f}, {(nfast - N * pe) / sg:+.2f} sigma; all electrons {N * (1 - ppi - pmu.mean()):.1f})")
# macroparticles: beam list + returned to streaming = loaded
m = re.search(r"returned from the beam list to streaming: (\d+)", open(log).read())
back = int(m.group(1))
left = sum(rows[k][-1][1] for k in order)
loaded = sum(rows[k][0][1] for k in order)
check("macroparticles: beam list at the end + returned to streaming = loaded", left + back == loaded, f"{left} + {back} = {loaded}")
sys.exit(0 if ok else 1)
