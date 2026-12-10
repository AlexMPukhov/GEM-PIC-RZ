"""Fig. 5 of the FEL paper (Sec. VI B): 1D time-dependent, averaged vs unaveraged, short bunches.
(a) relative difference of the peak power at z = 12 L_g1d to the averaged envelope model, against
    bunch FWHM / slippage per gain length, for rho = 0.01, 0.03, 0.1 (spp = 384 for 0.1);
(b) peak power along z for rho = 0.03, flat top 1 lambda_r (FWHM 3 lambda_r), three models.
Reads results/scan_*.npz; writes fig_shortbunch.pdf and shortbunch_table.txt."""
import glob, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MOD = ("avg_env", "unavg_env", "unavg_car")
LAB = {"avg_env": "averaged, envelope", "unavg_env": "unaveraged, envelope", "unavg_car": "unaveraged, carrier"}
EDGE = 2.0


def load(rho, lb, spp, m):
    return np.load(f"results/scan_rho{rho}_lb{lb}_e{EDGE}_spp{spp}_{m}.npz")


def at(r, zl):
    i = np.argmin(abs(r["s"] / r["Lg1d"] - zl))
    return r["Ppk"][i], r["eff"][i]


fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.8))
out = open("shortbunch_table.txt", "w")
out.write("# rho lb fwhm/slipLg  Ppk(12Lg): avg unavg_env unavg_car  eff(12Lg): avg unavg_env unavg_car  max|err| (3 models)\n")
for rho, spp, col in ((0.01, 96, "C0"), (0.03, 96, "C1"), (0.1, 384, "C2")):
    sl = 1 / (4 * np.pi * np.sqrt(3) * rho)
    lbs = sorted({float(re.search(r"_lb([0-9.]+)_", f).group(1))
                  for f in glob.glob(f"results/scan_rho{rho}_lb*_e{EDGE}_spp{spp}_avg_env.npz")})
    x, du, dc = [], [], []
    for lb in lbs:
        R = {m: load(rho, lb, spp, m) for m in MOD}
        P = {m: at(R[m], 12) for m in MOD}
        x.append((lb + EDGE) / sl)
        du.append(P["unavg_env"][0] / P["avg_env"][0] - 1)
        dc.append(P["unavg_car"][0] / P["avg_env"][0] - 1)
        out.write(f"{rho} {lb} {x[-1]:.2f}  " + " ".join(f"{P[m][0]:.3f}" for m in MOD) + "  " +
                  " ".join(f"{P[m][1]:.4f}" for m in MOD) + "  " +
                  " ".join(f"{np.nanmax(abs(R[m]['err'])):.1e}" for m in MOD) + "\n")
    ax[0].semilogx(x, 100 * np.array(du), "o-", color=col, label=rf"$\rho={rho}$")
    ax[0].semilogx(x, 100 * np.array(dc), "s--", color=col, mfc="none")
ax[0].axhline(0, color="k", lw=0.5)
ax[0].set_xlabel(r"bunch FWHM / slippage per $L_{g,1D}$")
ax[0].set_ylabel(r"$P_\mathrm{pk}$ vs averaged (%)")
ax[0].legend(fontsize=6, loc="lower left", title="solid: unaveraged envelope\ndashed: unaveraged carrier", title_fontsize=6)
ax[0].text(0.92, 0.95, "(a)", transform=ax[0].transAxes, va="top")
for m, ls in zip(MOD, ("-", "--", ":")):
    r = load(0.03, 1.0, 96, m)
    ax[1].semilogy(r["s"] / r["Lg1d"], r["Ppk"], ls, label=LAB[m])
ax[1].set_xlabel(r"$z/L_{g,1D}$")
ax[1].set_ylabel(r"$P_\mathrm{pk}/\rho P_b$")
ax[1].legend(fontsize=7)
ax[1].text(0.02, 0.95, r"(b) $\rho=0.03$, FWHM $3\lambda_r$", transform=ax[1].transAxes, va="top", fontsize=8)
fig.tight_layout()
fig.savefig("fig_shortbunch.pdf")
out.close()
print(open("shortbunch_table.txt").read())
