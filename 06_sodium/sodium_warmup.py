"""Na D lines during lamp warm-up: positions, widths,
D2/D1 area ratio, quantum defects and the Doppler width."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import numpy as np
import matplotlib.pyplot as plt
from spectro import (ensure_data, load, calibrate, air_to_vac, Log, DAY2, FIG_DIR, COL, CG,
                     R_INF, U_ME, K_B, C_LIGHT, SATURATION)

TIMES = (0, 30, 60, 120, 180, 300, 600)        # seconds after switch-on
NA_D = (588.995, 589.592)                      # literature D2, D1 (air, nm)
E_ION, M_NA = 41449.451, 22.98977              # ionization energy (cm^-1), mass (u)
R_NA = R_INF * 1e-2 / (1 + 1 / (M_NA * U_ME))  # cm^-1

ensure_data()
log = Log("06_sodium_warmup")
results = {}
for t in TIMES:
    x, y = load(DAY2 / f"{t} sec")
    lam = calibrate(x, with_repeatability=False)[0]
    y = y - min(y[:5].mean(), y[-5:].mean())
    mid = (lam > 589.2) & (lam < 589.6)
    dip = lam[mid][np.argmin(y[mid])]          # the doublet is split at the dip between the lines
    row = {}
    for name, lo, hi in (("D2", 588.0, dip), ("D1", dip, 590.3)):
        m = (lam >= lo) & (lam < hi)
        xx, yy = lam[m], y[m]
        above = np.where(yy > yy.max() / 2)[0]
        row[name] = dict(center=np.sum(xx[above] * yy[above]) / np.sum(yy[above]),
                         fwhm=xx[above[-1]] - xx[above[0]], area=np.trapezoid(yy, xx))
    saturated = y.max() > SATURATION - 1.5
    results[t] = row
    log(f"t={t:3d} s: D2 {row['D2']['center']:.2f} nm (FWHM {row['D2']['fwhm']:.2f}), "
        f"D1 {row['D1']['center']:.2f} nm (FWHM {row['D1']['fwhm']:.2f}), "
        f"area D2/D1 {row['D2']['area'] / row['D1']['area']:.2f}" + ("  saturated" if saturated else ""))

# quantum defects: 3P from the D lines (60 s scan), 3S from the ionization energy
for name, lit in (("D2", NA_D[0]), ("D1", NA_D[1])):
    e = 1 / (air_to_vac(results[60][name]["center"]) * 1e-7)
    log(f"3P level from {name}: quantum defect {3 - np.sqrt(R_NA / (E_ION - e)):.2f}")
log(f"3S ground state: quantum defect {3 - np.sqrt(R_NA / E_ION):.2f}")

# Eq. (9): Doppler width, and the temperature a 0.4 nm Doppler width would need
m_kg = M_NA * 1.66053907e-27
for T in (500.0, 2700.0):
    log(f"Doppler FWHM at {T:.0f} K: {589.0 * np.sqrt(8 * K_B * T * np.log(2) / (m_kg * C_LIGHT ** 2)) * 1e3:.1f} pm")
log(f"temperature for a 0.4 nm Doppler width: {m_kg * C_LIGHT ** 2 * (0.4 / 589.0) ** 2 / (8 * K_B * np.log(2)):.1e} K")
log.save()

fig, ax = plt.subplots(figsize=(COL, 2.6))
colors = plt.cm.viridis(np.linspace(0, 0.9, len(TIMES)))
for t, col in zip(TIMES, colors):
    x, y = load(DAY2 / f"{t} sec")
    ax.plot(calibrate(x, with_repeatability=False)[0], y, color=col, lw=0.8, label=f"{t} s")
ax.axhline(72.5, color=CG, ls=":", lw=0.6)
ax.text(588.05, 73.5, "detector saturation", fontsize=6, color=CG)
for lit in NA_D:
    ax.axvline(lit, color=CG, ls="--", lw=0.5)
ax.set_xlabel("Calibrated wavelength (nm)")
ax.xaxis.set_major_locator(plt.MaxNLocator(5))
ax.set_ylabel("Intensity (a.u.)")
ax.legend(loc="upper center", fontsize=6, ncol=4, bbox_to_anchor=(0.5, -0.25), handlelength=1, columnspacing=0.8)
fig.tight_layout()
fig.savefig(FIG_DIR / "fig8_sodium.png")
