"""Calibrated hydrogen and helium line positions, shared by several analyses."""
import numpy as np
from spectro import DAY1, DAY2, load, fit_line, calibrate

# He: literature air wavelength (nm), start guess on the raw scale, transition, singlet (S) / triplet (T)
HE_LINES = [
    (388.865, 388.22, "3^3P -> 2^3S", "T"), (396.473, 395.87, "4^1P -> 2^1S", "S"),
    (412.081, 411.56, "5^3S -> 2^3P", "T"), (414.376, 413.84, "6^1D -> 2^1P", "S"),
    (438.793, 438.28, "5^1D -> 2^1P", "S"), (447.148, 446.67, "4^3D -> 2^3P", "T"),
    (471.314, 470.96, "4^3S -> 2^3P", "T"), (492.193, 491.86, "4^1D -> 2^1P", "S"),
    (501.568, 501.15, "3^1P -> 2^1S", "S"), (504.774, 504.37, "4^1S -> 2^1P", "S"),
    (587.562, 587.37, "3^3D -> 2^3P", "T"), (667.815, 667.73, "3^1D -> 2^1P", "S"),
    (706.519, 706.51, "3^3S -> 2^3P", "T"), (728.135, 728.18, "3^1S -> 2^1P", "S")]


def hydrogen_lines():
    """Balmer lines n = 3, 4, 5: raw fit and calibrated wavelength (air) with error."""
    xa, ya = load(DAY1 / "H 0.2mm both 654-658")
    xb, yb = load(DAY1 / "H 0.2mm both 408-550")
    fits = {3: fit_line(xa, ya, 656.1, 0.6), 4: fit_line(xb, yb, 485.65, 0.6), 5: fit_line(xb, yb, 433.55, 0.5)}
    out = {}
    for n, f in fits.items():
        lam, err = calibrate(f["mu"], f["dmu"])
        out[n] = dict(fit=f, lam=lam[0], err=err[0])
    return out


def helium_lines():
    """All 14 He lines: literature, calibrated wavelength (air), error, transition, S/T, height."""
    x, y = load(DAY2 / "Helium 385-730 nm")
    out = []
    for lit, guess, tr, st in HE_LINES:
        f = fit_line(x, y, guess)
        lam, err = calibrate(f["mu"], f["dmu"])
        out.append(dict(lit=lit, raw=f["mu"], lam=lam[0], err=err[0], tr=tr, st=st, A=f["A"]))
    return out
