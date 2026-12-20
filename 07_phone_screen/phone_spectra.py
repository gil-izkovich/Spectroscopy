"""Spectra of the blue, green and red subpixels of the phone screen
(Samsung Galaxy A36, full-screen pure RGB colors, 1 mm slits)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import numpy as np
import matplotlib.pyplot as plt
from spectro import ensure_data, load, calibrate, Log, DAY2, FIG_DIR, COL, C1, C2, C3

SCANS = [("blue", "yam phone true blue440-470 nm 1mm slit", C1),
         ("green", "yam_phone 500-584 1mm", C3),
         ("red", "yam phone red 610-635 nm 1mm slit", C2)]

ensure_data()
log = Log("07_phone_spectra")
fig, ax = plt.subplots(figsize=(COL, 2.2))
for color, fname, c in SCANS:
    x, y = load(DAY2 / fname)
    lam = calibrate(x, with_repeatability=False)[0]
    ys = np.convolve(y, np.ones(25) / 25, mode="same")      # 25-point running mean against noise
    k = np.argmax(ys[15:-15]) + 15
    above = np.where(ys[15:-15] > ys[k] / 2)[0] + 15
    if above[0] > 15 and above[-1] < len(ys) - 16:
        log(f"{color}: peak {lam[k]:.0f} nm, FWHM {lam[above[-1]] - lam[above[0]]:.0f} nm")
    else:
        # the scan ends before the short-wavelength side reaches half maximum:
        # estimate the width as twice the long-wavelength half-width (symmetric band assumed)
        half_red = lam[above[-1]] - lam[k]
        log(f"{color}: peak {lam[k]:.0f} nm, FWHM approximately {2 * half_red:.0f} nm "
            f"(2 x long-wavelength half-width {half_red:.1f} nm)")
    ax.plot(lam, y, color=c, lw=0.5)
log.save()
ax.set_xlabel("Calibrated wavelength (nm)")
ax.set_ylabel("Intensity (a.u.)")
fig.savefig(FIG_DIR / "fig9_phone.png")
