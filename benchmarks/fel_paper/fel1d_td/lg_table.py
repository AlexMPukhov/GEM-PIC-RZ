"""effective power gain length of the peak power (fit between 1e-2 and 0.3 rho P_b) for every scan case"""
import glob, re
import numpy as np
for f in sorted(glob.glob("results/scan_*_avg_env.npz")):
    row = []
    for m in ("avg_env", "unavg_env", "unavg_car"):
        r = np.load(f.replace("avg_env", m))
        s, P = r["s"], r["Ppk"]
        k = (P > 1e-2) & (P < 0.3) & (s < s[np.argmax(P)])
        lg = 1 / np.polyfit(s[k], np.log(P[k]), 1)[0] / r["Lg1d"] if k.sum() > 4 else np.nan
        row.append(lg)
    print(f[13:-12], " Lg/Lg1d avg %.3f unavg_env %.3f unavg_car %.3f   unavg_env/avg-1 %+.3f car/avg-1 %+.3f" % (*row, row[1] / row[0] - 1, row[2] / row[0] - 1))
