"""Shared tools for the atomic spectroscopy analysis: data loading, constants,
Gaussian line fits and the Hg wavelength calibration used for every measurement."""
import os
import zipfile
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from scipy.optimize import curve_fit

# folders
CODE_DIR = Path(__file__).resolve().parents[1]
DATA_DIR = Path(os.environ.get("SPECTRO_DATA", CODE_DIR.parent / "data"))
RESULTS_DIR = CODE_DIR / "results"
FIG_DIR = RESULTS_DIR / "figures"
DAY1 = DATA_DIR / "yam and gil"      # day 1: Hg, H, D, slit scans, background, blackbody
DAY2 = DATA_DIR / "second day"       # day 2: He, Rb, Na warm-up, phone screen


def ensure_data():
    """Unzip the raw lab files on the first run."""
    for name, folder in (("yam and gil.zip", DAY1), ("second day.zip", DAY2)):
        if not folder.exists():
            zipfile.ZipFile(DATA_DIR / name).extractall(DATA_DIR)
    FIG_DIR.mkdir(parents=True, exist_ok=True)


def load(path):
    """Two-column scan file: wavelength (nm), intensity (a.u.)."""
    a = np.loadtxt(path)
    return a[:, 0], a[:, 1]


class Log:
    """Prints results and saves them to results/<name>.txt."""

    def __init__(self, name):
        self.name, self.lines = name, []

    def __call__(self, *parts):
        s = " ".join(str(p) for p in parts)
        print(s)
        self.lines.append(s)

    def save(self):
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        (RESULTS_DIR / f"{self.name}.txt").write_text("\n".join(self.lines) + "\n")


# plot style
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "legend.fontsize": 7,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False, "savefig.dpi": 400,
                     "savefig.bbox": "tight", "lines.linewidth": 1.0})
C1, C2, C3, CG = "#1f5fa8", "#d1661c", "#2e8b57", "#6b6b6b"
COL = 3.4                                # figure width for one report column (inches)

# constants
STEP = 0.02                              # scan step (nm)
SIG_STEP = STEP / np.sqrt(12)            # read-out uncertainty of a line center (nm)
SPEX_REPEAT = 0.2 / np.sqrt(3)           # SPEX 1680 repeatability +-0.2 nm as a uniform distribution (nm)
R_INF = 10973731.568160                  # m^-1
ME_MP = 1 / 1836.15267343                # electron / proton mass
ME_MD = 1 / 3670.48296788                # electron / deuteron mass
R_H = R_INF / (1 + ME_MP)                # m^-1
U_ME = 1822.888486                       # electron masses per atomic mass unit
H_PLANCK, C_LIGHT, K_B = 6.62607015e-34, 2.99792458e8, 1.380649e-23
SATURATION = 72.8                        # detector saturation level (a.u.)

# literature air wavelengths (nm), NIST Atomic Spectra Database
BALMER = {3: 656.279, 4: 486.135, 5: 434.047}


def air_to_vac(lam_nm):
    """Air to vacuum wavelength with the Peck and Reeder (1972) refractive index
    of air, the formula used by the NIST Atomic Spectra Database."""
    lam_air = np.asarray(lam_nm, dtype=float)
    lam_vac = lam_air
    for _ in range(3):                   # the formula uses the vacuum wavenumber
        s2 = (1e3 / lam_vac) ** 2        # (1/um)^2
        n = 1 + 1e-8 * (8060.51 + 2480990 / (132.274 - s2) + 17455.7 / (39.32957 - s2))
        lam_vac = lam_air * n
    return lam_vac


# line fits
def gauss(x, A, mu, s, c):
    return A * np.exp(-0.5 * ((x - mu) / s) ** 2) + c


def fit_line(x, y, guess, half_window=0.5):
    """Gaussian plus constant background fitted within +-half_window of the guess.
    The center error combines the fit error with the 0.02 nm scan step."""
    m = (x > guess - half_window) & (x < guess + half_window)
    xx, yy = x[m], y[m]
    i = np.argmax(yy)
    p, cov = curve_fit(gauss, xx, yy, p0=[yy[i] - yy.min(), xx[i], 0.12, yy.min()])
    return dict(mu=p[1], dmu=np.hypot(np.sqrt(cov[1, 1]), SIG_STEP), A=p[0], sig=abs(p[2]),
                c=p[3], x=xx, y=yy, p=p)


def chi2_red(residuals, errors, n_par):
    chi2 = np.sum((residuals / errors) ** 2)
    dof = len(residuals) - n_par
    return chi2 / dof, stats.chi2.sf(chi2, dof)


# Hg wavelength calibration
HG_LINES = {404.656: 404.0, 407.783: 407.15, 435.833: 435.3, 491.607: 491.2,
            546.074: 545.6, 576.960: 576.6, 579.066: 578.7}     # literature: start guess (nm)


def hg_calibration(deg=1):
    """Fit the correction (literature - measured) of the seven Hg lines with a polynomial
    (straight line in the report, Eq. 11). Errors are not rescaled."""
    x, y = load(DAY1 / "400-580 Hg spectrum")
    fits = [fit_line(x, y, g) for g in HG_LINES.values()]
    lit = np.array(list(HG_LINES))
    meas = np.array([f["mu"] for f in fits])
    dmeas = np.array([f["dmu"] for f in fits])
    corr = lit - meas
    c, cov = np.polyfit(meas, corr, deg, w=1 / dmeas, cov="unscaled")
    res = corr - np.polyval(c, meas)
    chi2r, p = chi2_red(res, dmeas, deg + 1)
    return dict(c=c, cov=cov, deg=deg, lit=lit, meas=meas, dmeas=dmeas, res=res, chi2r=chi2r, p=p)


CAL = None


def calibrate(lam, dlam=0.0, with_repeatability=True):
    """Calibrated wavelength and its error: line error, calibration-fit error and
    (by default) the instrument repeatability, added in quadrature."""
    global CAL
    if CAL is None:
        CAL = hg_calibration()
    lam = np.atleast_1d(np.asarray(lam, float))
    J = np.vander(lam, CAL["deg"] + 1)
    band = np.sqrt(np.einsum("ij,jk,ik->i", J, CAL["cov"], J))
    err = np.hypot(np.atleast_1d(dlam), band)
    if with_repeatability:
        err = np.hypot(err, SPEX_REPEAT)
    return lam + np.polyval(CAL["c"], lam), err
