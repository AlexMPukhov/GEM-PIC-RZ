"""Scan of fel1d_td: bunch length against slippage per gain length, three models.
usage: python3 scan.py validate
       python3 scan.py scan RHO LB1,LB2,... [SPP]   -> results/*.npz and one table line per bunch length
Undulator length 20 L_g1d (steady-state saturation of the seeded beam at ~12 L_g1d). Compared at z = 12 and 20 L_g1d:
extracted energy (fraction of the beam energy of the whole bunch) and peak power (units rho P_b)."""
import sys, os, time
import numpy as np
import fel1d_td as F

os.makedirs("results", exist_ok=True)
MODELS = ("avg_env", "unavg_env", "unavg_car")


def gain_len(s, P, lo, hi):
    m = (P > lo) & (P < hi) & (s < s[np.argmax(P)])
    return 1 / np.polyfit(s[m], np.log(P[m]), 1)[0] if m.sum() > 4 else np.nan


def at(r, zl):
    i = np.argmin(abs(r["s"] / r["Lg1d"] - zl))
    return r["eff"][i], r["Ppk"][i]


if sys.argv[1] == "validate":
    for rho in (0.01, 0.03):
        nper = int(round(18 / (4 * np.pi * np.sqrt(3) * rho)))
        for mdl in MODELS:
            t = time.time()
            r = F.run(mdl, rho, lb_lr=1.5 * nper + 20, nper=nper, edge_lr=4)
            i = np.argmax(r["Ppk"])
            print(f"rho {rho} {mdl:10s} Lg/Lg1d {gain_len(r['s'], r['Ppk'], 1e-2, 0.3) / r['Lg1d']:.3f}  "
                  f"Ppk_max/rhoPb {r['Ppk'][i]:.3f} at z/Lg1d {r['s'][i] / r['Lg1d']:.1f}  "
                  f"max|err| {np.max(abs(r['err'])):.1e}  ({time.time() - t:.0f} s)", flush=True)
            np.savez(f"results/val_rho{rho}_{mdl}.npz", **r)
elif sys.argv[1] == "scan":
    rho = float(sys.argv[2])
    spp = int(sys.argv[4]) if len(sys.argv) > 4 else 96
    edge = float(os.environ.get("EDGE", 2))
    sl = 1 / (4 * np.pi * np.sqrt(3) * rho)            # slippage per L_g1d in lambda_r (= L_g1d in periods)
    nper = int(np.ceil(20 * sl))
    for lb in [float(x) for x in sys.argv[3].split(",")]:
        res = {}
        for mdl in MODELS:
            r = F.run(mdl, rho, lb_lr=lb, nper=nper, edge_lr=edge, spp=spp)
            np.savez(f"results/scan_rho{rho}_lb{lb}_e{edge}_spp{spp}_{mdl}.npz", **r)
            res[mdl] = r
        line = f"rho {rho} lb {lb:5.1f}+2x{edge:.0f} lr  (lb+edge)/slipLg {(lb + edge) / sl:5.2f} |"
        for zl in (12, 20):
            a, u, cc = (at(res[m], zl) for m in MODELS)
            line += (f" z={zl}Lg: eff {a[0]:.4f} {u[0]:.4f} {cc[0]:.4f} Ppk {a[1]:.3f} {u[1]:.3f} {cc[1]:.3f}"
                     f" (unavg/avg-1 eff {u[0] / a[0] - 1:+.3f} Ppk {u[1] / a[1] - 1:+.3f}) |")
        line += " max|err| " + " ".join(f"{np.nanmax(abs(res[m]['err'])):.1e}" for m in MODELS)
        print(line, flush=True)
