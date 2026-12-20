"""Gaussian, Lorentzian and Voigt fits to six isolated, unsaturated lines."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))

import numpy as np
from scipy.optimize import curve_fit
from scipy.special import voigt_profile
from spectro import ensure_data, load, gauss, chi2_red, Log, DAY1, DAY2

NOISE = 0.0081      # background noise (a.u.), from background_transfer.py


def lorentz(x, A, mu, g, c):
    return A / (1 + ((x - mu) / g) ** 2) + c


def voigt(x, A, mu, s, g, c):
    return A * voigt_profile(x - mu, s, g) / voigt_profile(0, s, g) + c


ensure_data()
log = Log("01_line_shape")
scans = {"Hg": load(DAY1 / "400-580 Hg spectrum"), "He": load(DAY2 / "Helium 385-730 nm"),
         "Rb": load(DAY2 / "Rubidium 415-800 nm")}
lines = [("Hg", 435.83, 435.3), ("Hg", 546.07, 545.64), ("He", 447.15, 446.67),
         ("He", 501.57, 501.15), ("He", 706.52, 706.51), ("Rb", 629.83, 629.71)]
for el, lit, guess in lines:
    x, y = scans[el]
    m = (x > guess - 0.6) & (x < guess + 0.6)
    xx, yy = x[m], y[m]
    i = np.argmax(yy)
    err = np.sqrt(NOISE ** 2 + (0.01 * yy) ** 2)     # noise plus 1 % intensity fluctuation
    chi = {}
    for name, f, p0 in [("Gaussian", gauss, [yy[i], xx[i], 0.14, 0]),
                        ("Lorentzian", lorentz, [yy[i], xx[i], 0.15, 0]),
                        ("Voigt", voigt, [yy[i], xx[i], 0.12, 0.02, 0])]:
        p, _ = curve_fit(f, xx, yy, p0=p0, sigma=err, maxfev=20000)
        chi[name] = (chi2_red(yy - f(xx, *p), err, len(p))[0], p)
    sv = chi["Voigt"][1]
    log(f"{el} {lit}: chi2_red Gaussian {chi['Gaussian'][0]:.0f}, Lorentzian {chi['Lorentzian'][0]:.0f} "
        f"(ratio {chi['Lorentzian'][0] / chi['Gaussian'][0]:.1f}), Voigt {chi['Voigt'][0]:.0f} "
        f"(Gaussian sigma {abs(sv[2]):.3f} nm, Lorentzian gamma {abs(sv[3]):.3f} nm)")
log.save()
