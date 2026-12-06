#!/usr/bin/env python3
"""Muon in a tapered plasma: figures and numbers from the runs of make_deck.sh (see README.md).

  python3 plot.py taper.deck [uniform.deck] [-o muon_taper.png]

Reads the decks (parameters in their header comments, density table, bunch positions) and the output directories
named in them (bunches.txt, axis_NNNNN.txt). For the witness it compares
  - the distance xi behind the driver with xi0 + int (1/beta - 1) dz of its own energy (kinematics) and with the
    design xi_d(z) of gamma = gamma0 + a z that defines the density profile,
  - the energy with the design gamma0 + a z,
  - the phase in the wake bucket, measured from the zero crossings of the on-axis E_z around the witness.
"""
import argparse
import glob
import os
import re
import sys

import numpy as np

MC2 = {"muon": 105.6583755, "mu": 105.6583755, "pion": 139.57039, "pi": 139.57039}


def read_deck(path):
    text = open(path).read()
    d = {"path": path}
    m = re.search(r"n0 = ([\d.e+-]+) cm\^-3 \(c/omega_p = ([\d.]+) um\), (\w+)[-+] of ([\d.e+-]+) MeV \(gamma0 = ([\d.]+)\)"
                  r" at xi0 = ([\d.e+-]+) um", text)
    d["n0"], d["kp"], sp, d["ekin"], d["g0"], d["xi0"] = (float(m.group(1)), float(m.group(2)), m.group(3),
                                                         float(m.group(4)), float(m.group(5)), float(m.group(6)))
    d["mc2"] = MC2[sp]
    m = re.search(r"design gradient ([\d.e+-]+) GV/m \(d gamma / dz = ([\d.]+) / m\)", text)
    d["grad"], d["a"] = float(m.group(1)), float(m.group(2))
    d["lambda0"] = float(re.search(r"lambda0 = ([\d.]+) um", text).group(1))
    d["dir"] = os.path.join(os.path.dirname(path) or ".", re.search(r"output \{ dir = (\S+);", text).group(1))
    zp = re.search(r"z_points = (.*) mm", text)
    if zp:
        d["zp"] = np.array([float(x) for x in zp.group(1).split(",")]) * 1e-3
        d["zv"] = np.array([float(x) for x in re.search(r"z_values = (.*)", text).group(1).split(",")])
    else:
        d["zp"], d["zv"] = np.array([0.0, 1e3]), np.array([1.0, 1.0])
    return d


def bunch(d, name):
    rows = [l.split() for l in open(os.path.join(d["dir"], "bunches.txt")) if not l.startswith("#")]
    r = np.array([[float(x) for i, x in enumerate(l) if i != 2] for l in rows if l[2] == name])
    # columns: step z[mm] N Q E dE sx sy ex ey zeta sz
    return {"step": r[:, 0].astype(int), "z": r[:, 1] * 1e-3, "N": r[:, 2], "E": r[:, 4], "sx": r[:, 6], "zeta": r[:, 10]}


def analyse(d):
    w, drv = bunch(d, "witness"), bunch(d, "driver")
    eunit = 3.2107e3 / d["lambda0"]                       # m_e c omega0 / e [GV/m]
    g = 1.0 + w["E"] / d["mc2"]
    xi = drv["zeta"] - w["zeta"]
    slip_rate = g / np.sqrt(g * g - 1.0) - 1.0
    xi_kin = xi[0] + np.concatenate(([0.0], np.cumsum(0.5 * (slip_rate[1:] + slip_rate[:-1]) * np.diff(w["z"])))) * 1e6
    gd = d["g0"] + d["a"] * w["z"]
    xi_d = d["xi0"] + (np.sqrt(gd**2 - 1) - gd - np.sqrt(d["g0"]**2 - 1) + d["g0"]) / d["a"] * 1e6
    n = np.interp(w["z"], d["zp"], d["zv"])
    # on-axis field at the output steps: at the witness, the accelerating peak of its bucket, the phase
    zs, ez, epk, ph = [], [], [], []
    for f in sorted(glob.glob(os.path.join(d["dir"], "axis_*.txt"))):
        k = int(f[-9:-4])
        i = np.where(w["step"] == k)[0]
        if k == 0 or len(i) == 0 or w["N"][i[0]] == 0:
            continue
        i = i[0]
        a = np.loadtxt(f)
        x = drv["zeta"][i] - a[::-1, 0]                    # distance behind the driver, increasing
        e = a[::-1, 2] * eunit
        kpl = d["kp"] / np.sqrt(max(n[i], 1e-3))           # local c / omega_p
        m = max(1, int(0.3 * kpl / (x[1] - x[0])))
        es = np.convolve(e, np.ones(m) / m, mode="same")   # smoothed over 0.3 c / omega_p (spikes of the nonlinear wake)
        zs.append(w["z"][i])
        ez.append(-np.interp(xi[i], x, e))                 # e E_z > 0: accelerates a negative particle
        near = np.abs(x - xi[i]) < np.pi * kpl
        epk.append(-es[near].min())
        # phase: position between the zero crossings (+ to - going backward: start of the accelerating half)
        c = np.where((es[:-1] > 0) & (es[1:] <= 0) & (x[:-1] > 0.5 * d["kp"]))[0]
        xc = x[c] + (x[c + 1] - x[c]) * es[c] / (es[c] - es[c + 1])
        j = np.searchsorted(xc, xi[i]) - 1
        ph.append((xi[i] - xc[j]) / (xc[j + 1] - xc[j]) * 360.0 if 0 <= j < len(xc) - 1 else np.nan)
    return dict(w=w, xi=xi, xi_kin=xi_kin, xi_d=xi_d, gd=gd, n=n, zs=np.array(zs), ez=np.array(ez), epk=np.array(epk),
                ph=np.array(ph), eunit=eunit, drv=drv)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("decks", nargs="+")
    ap.add_argument("-o", default="muon_taper.png")
    args = ap.parse_args()
    runs = [(read_deck(p), None) for p in args.decks]
    runs = [(d, analyse(d)) for d, _ in runs]
    for d, r in runs:
        w = r["w"]
        ok = w["N"] > 0
        print(f"{d['path']}: {int(w['N'][0])} macroparticles, {int(w['N'][-1])} at z = {w['z'][-1]:.3f} m")
        print(f"  energy {w['E'][0]:.1f} -> {w['E'][ok][-1]:.1f} MeV (max {w['E'][ok].max():.1f} MeV at z = "
              f"{w['z'][ok][np.argmax(w['E'][ok])]:.3f} m); design {d['ekin'] + d['grad'] * 1e3 * w['z'][-1]:.1f} MeV")
        print(f"  xi behind the driver {r['xi'][0]:.0f} -> {r['xi'][ok][-1]:.0f} um; kinematic formula with the measured "
              f"energy: max deviation {np.abs(r['xi'] - r['xi_kin'])[ok].max():.2f} um; design xi_d: "
              f"{r['xi_d'][ok][-1]:.0f} um")
        if len(r["ph"]):
            print(f"  phase in the bucket [deg from the zero crossing]: start {r['ph'][0]:.0f}, min {np.nanmin(r['ph']):.0f}, "
                  f"max {np.nanmax(r['ph']):.0f}, end {r['ph'][-1]:.0f};  e E_z at the witness: mean "
                  f"{np.mean(r['ez']):.3f} GV/m")
        print("  z[m]   n/n0   E[MeV]  E_design  xi[um]  xi_design  N   sigma_x[um]")
        for i in range(0, len(w["z"]), max(1, len(w["z"]) // 10)):
            print(f"  {w['z'][i]:.3f} {r['n'][i]:.4f} {w['E'][i]:8.2f} {(r['gd'][i] - 1) * d['mc2']:8.2f} "
                  f"{r['xi'][i]:8.1f} {r['xi_d'][i]:8.1f} {int(w['N'][i]):5d} {w['sx'][i]:7.1f}")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        sys.exit("matplotlib not found: no figure")
    fig, ax = plt.subplots(2, 3, figsize=(15, 7.5), constrained_layout=True)
    col = ["C3", "C0", "C2", "C1", "C4", "C5"]
    for k, (d, r) in enumerate(runs):
        w = r["w"]
        ok = w["N"] > 0.5 * w["N"][0]
        lab = os.path.basename(d["dir"])
        zin = d["zp"] <= w["z"][-1] * 1.001
        ax[0, 0].plot(d["zp"][zin] * 100, d["zv"][zin], col[k], label=lab)
        ax[0, 1].plot(w["z"][ok] * 100, w["E"][ok], col[k], label=lab)
        ax[0, 2].plot(w["z"][ok] * 100, r["xi"][ok] * 1e-3, col[k], label=lab)
        ax[0, 2].plot(w["z"][ok] * 100, r["xi_kin"][ok] * 1e-3, "k:", lw=1,
                      label=r"$\xi_0+\int(1/\beta-1)\,dz$, measured $\gamma$" if k == 0 else None)
        okp = np.isin(np.round(r["zs"], 6), np.round(w["z"][ok], 6))
        ax[1, 0].plot(r["zs"][okp] * 100, r["ez"][okp], col[k], label=lab)
        ax[1, 0].plot(r["zs"][okp] * 100, r["epk"][okp], col[k], ls=":", lw=1)
        ax[1, 1].plot(r["zs"][okp] * 100, r["ph"][okp], col[k], label=lab)
        ax[1, 2].plot(w["z"] * 100, w["N"] / w["N"][0], col[k], label=lab)
    d, r = runs[0]
    z = r["w"]["z"]
    ax[0, 1].plot(z * 100, (r["gd"] - 1) * d["mc2"], "k--", lw=1, label=r"design $\gamma_0 + a z$")
    ax[0, 2].plot(z * 100, r["xi_d"] * 1e-3, "k--", lw=1, label=r"design $\xi_d(z)$")
    ax[1, 0].axhline(d["grad"], color="k", ls="--", lw=1, label="design gradient")
    ax[0, 0].set_ylabel(r"$n(z)/n_0$"); ax[0, 1].set_ylabel("kinetic energy [MeV]")
    ax[0, 2].set_ylabel(r"$\xi$ behind the driver [mm]")
    ax[1, 0].set_ylabel(r"$e E_z$ on the axis [GV/m]")
    ax[1, 0].text(0.02, 0.03, "solid: at the witness; dotted: accelerating peak of its bucket",
                  transform=ax[1, 0].transAxes, fontsize=8)
    ax[1, 1].set_ylabel("phase in the bucket [deg]"); ax[1, 2].set_ylabel("fraction of the witness in the window")
    ax[1, 1].set_ylim(0, 360); ax[1, 1].axhspan(0, 90, color="0.9", zorder=0)
    ax[1, 1].text(0.02, 0.9, "0 = zero of $E_z$, accelerating behind it;\ngrey: also focusing (linear wake)",
                  transform=ax[1, 1].transAxes, fontsize=8)
    for a in ax.flat:
        a.set_xlabel("z [cm]"); a.legend(fontsize=8); a.grid(alpha=0.3)
    fig.suptitle(f"{d['ekin']:.0f} MeV witness, n0 = {d['n0']:.3g} cm$^{{-3}}$, design gradient {d['grad']} GV/m")
    fig.savefig(args.o, dpi=130)
    print("figure:", args.o)


if __name__ == "__main__":
    main()
