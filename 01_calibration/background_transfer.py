"""Background noise, dynamic range and the
transfer function of the system from the blackbody lamp."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))

import numpy as np
import matplotlib.pyplot as plt
from spectro import (ensure_data, load, air_to_vac, Log, DAY1, DAY2, FIG_DIR, COL, C3,
                     H_PLANCK, C_LIGHT, K_B)

T_LAMP, T_LOW, T_HIGH = 2900.0, 2500.0, 3000.0     # lamp temperature (K) and the range checked

ensure_data()
log = Log("01_background_transfer")

# background noise: lamp-off scan, away from stray Hg lines
xb, yb = load(DAY1 / "background_noise_400-800")
quiet = np.ones_like(xb, bool)
for lam in (435.8, 546.1, 577.0, 579.1):
    quiet &= np.abs(xb - (lam - 0.45)) > 1.0
noise = yb[quiet].std()
saturation = max(load(p)[1].max() for p in list(DAY1.rglob("*")) + list(DAY2.rglob("*")) if p.is_file())
log(f"background noise {noise:.4f} a.u., detection threshold (3 sigma) {3 * noise:.3f} a.u.")
log(f"saturation {saturation:.1f} a.u., dynamic range {saturation / (3 * noise):.0f}")

# transfer function H = (I_meas - I_bg) / Planck, normalized to 1
x, y = load(DAY1 / "trans_blackbody_400-800")
lam_m = air_to_vac(x) * 1e-9


def transfer(T):
    planck = 1 / lam_m ** 5 / np.expm1(H_PLANCK * C_LIGHT / (lam_m * K_B * T))
    h = (y - yb.mean()) / planck
    return h / np.nanmax(h[(x > 420) & (x < 790)])


H, H_lo, H_hi = transfer(T_LAMP), transfer(T_LOW), transfer(T_HIGH)
log(f"transfer function ({T_LAMP:.0f} K) peaks at {x[np.argmax(H)]:.0f} nm; "
    f"H(425 nm) = {np.interp(425, x, H):.2f}, H(800 nm) = {np.interp(799, x, H):.2f}")
log.save()

fig, ax = plt.subplots(figsize=(COL, 2.2))
ax.fill_between(x, np.minimum(H_lo, H_hi), np.maximum(H_lo, H_hi), color=C3, alpha=0.25, lw=0,
                label=f"T = {T_LOW:.0f}-{T_HIGH:.0f} K")
ax.plot(x, H, color=C3, lw=0.8, label=f"T = {T_LAMP:.0f} K")
ax.legend(loc="lower center")
ax.set_ylabel("Relative response H")
ax.set_xlabel("Wavelength (nm)")
ax.set_ylim(0, 1.1)
fig.savefig(FIG_DIR / "fig4_transfer_function.png")
