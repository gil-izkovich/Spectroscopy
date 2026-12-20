"""Balmer lines and the Rydberg constant R_H."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))

import numpy as np
import matplotlib.pyplot as plt
from spectro import (ensure_data, calibrate, air_to_vac, gauss, chi2_red, Log, BALMER, R_H,
                     FIG_DIR, COL, C1, C2, CG)
from lines import hydrogen_lines

ensure_data()
log = Log("02_rydberg_constant")
H = hydrogen_lines()
n = np.array(sorted(H))
inv_lam, dinv = [], []
for k in n:
    lam, err = H[k]["lam"], H[k]["err"]
    lam_vac = air_to_vac(lam)
    inv_lam.append(1 / (lam_vac * 1e-9))
    dinv.append(err / lam_vac / (lam_vac * 1e-9))
    log(f"n={k}: calibrated {lam:.3f} +- {err:.3f} nm (air), literature {BALMER[k]:.3f}, "
        f"{(lam - BALMER[k]) / err:+.1f} sigma")
inv_lam, dinv = np.array(inv_lam), np.array(dinv)

# weighted fit of 1/lambda_vac = R * (1/4 - 1/n^2) with R the only free parameter
X = 0.25 - 1 / n ** 2
R = np.sum(inv_lam * X / dinv ** 2) / np.sum(X ** 2 / dinv ** 2)
dR = 1 / np.sqrt(np.sum(X ** 2 / dinv ** 2))
chi, _ = chi2_red(inv_lam - R * X, dinv, 1)
log(f"R_H = ({R * 1e-7:.5f} +- {dR * 1e-7:.5f}) x 10^7 m^-1, chi2_red = {chi:.2f}")
log(f"accepted R_H = {R_H * 1e-7:.5f} x 10^7 m^-1: {(R - R_H) / dR:+.1f} sigma, {(R / R_H - 1) * 100:+.3f} %")
log.save()

fig = plt.figure(figsize=(COL, 4.0))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.1])
axs = [fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])]
for ax, k, label in [(axs[0], 3, r"H$_\alpha$"), (axs[1], 4, r"H$_\beta$")]:
    f = H[k]["fit"]
    ax.plot(calibrate(f["x"], with_repeatability=False)[0], f["y"], ".", ms=2, color=C1, label="data")
    xf = np.linspace(f["x"].min(), f["x"].max(), 300)
    ax.plot(calibrate(xf, with_repeatability=False)[0], gauss(xf, *f["p"]), color=C2, lw=0.8, label="Gaussian fit")
    ax.axvline(BALMER[k], color=CG, ls=":", lw=0.8, label="literature")
    ax.set_title(label, loc="left")
    ax.set_xlabel("Wavelength (nm)")
    ax.locator_params(axis="x", nbins=3)
axs[0].set_ylabel("Intensity (a.u.)")
axs[0].legend(loc="upper left", fontsize=6, handlelength=1)
axs[0].set_ylim(top=H[3]["fit"]["y"].max() * 1.6)
ax = axs[2]
ax.errorbar(X, inv_lam * 1e-6, dinv * 1e-6, fmt="o", ms=3, color=C1, capsize=2)
xx = np.linspace(0, 0.22, 10)
ax.plot(xx, R * xx * 1e-6, color=C2, lw=0.8)
ax.set_xlabel(r"$1/4-1/n^2$")
ax.set_ylabel(r"$1/\lambda_{\rm vac}$ ($\mu$m$^{-1}$)")
ax.text(0.215, 0.3, f"$R_H$ = ({R * 1e-7:.5f} $\\pm$ {dR * 1e-7:.5f})" + r"$\times10^7$ m$^{-1}$", fontsize=7, ha="right")
fig.tight_layout()
fig.savefig(FIG_DIR / "fig5_hydrogen.png")
