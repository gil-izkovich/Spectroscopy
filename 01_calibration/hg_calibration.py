"""Linear wavelength calibration from seven Hg lines."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))

import numpy as np
import matplotlib.pyplot as plt
from spectro import ensure_data, hg_calibration, Log, FIG_DIR, COL, C1, CG, SPEX_REPEAT

ensure_data()
log = Log("01_hg_calibration")
cal = hg_calibration(deg=1)
a1, a0 = cal["c"]
log(f"correction = a0 + a1 * lambda_meas: a0 = {a0:.4f} nm, a1 = {a1:.6f}")
log(f"chi2_red = {cal['chi2r']:.1f}, rms residual = {cal['res'].std() * 1e3:.0f} pm")
for lit, m, dm in zip(cal["lit"], cal["meas"], cal["dmeas"]):
    log(f"  Hg {lit:.3f} nm: measured {m:.3f} +- {dm:.3f}, correction {lit - m:+.3f} nm")
log(f"instrument repeatability added to every line: {SPEX_REPEAT:.3f} nm (+-0.2 nm, uniform)")
log.save()

fig, (ax, ax_res) = plt.subplots(2, 1, figsize=(COL, 3.4), sharex=True, gridspec_kw={"height_ratios": [2, 1]})
xs = np.linspace(380, 800, 400)
ax.errorbar(cal["meas"], cal["lit"] - cal["meas"], cal["dmeas"], fmt="o", ms=3, color=C1, capsize=1.5, label="Hg lines")
ax.plot(xs, np.polyval(cal["c"], xs), color=C1, lw=0.8, label="linear fit to Hg")
ax_res.errorbar(cal["meas"], cal["res"] * 1e3, cal["dmeas"] * 1e3, fmt="o", ms=3, color=C1, capsize=1.5)
ax_res.axhline(0, color=CG, lw=0.6)
ax.set_ylabel(r"$\lambda_{\rm lit}-\lambda_{\rm meas}$ (nm)")
ax_res.set_ylabel("Residual (pm)")
ax_res.set_xlabel(r"Measured wavelength $\lambda_{\rm meas}$ (nm)")
ax.legend(loc="upper right")
fig.align_ylabels()
fig.savefig(FIG_DIR / "fig3_calibration.png")
