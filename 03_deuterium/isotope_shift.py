"""H-alpha / D-alpha isotope shift, the mass ratio
m_D/m_H and the deuterium fraction of the lamp, from the instructor's four D-lamp scans."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from spectro import ensure_data, load, air_to_vac, Log, DATA_DIR, BALMER, ME_MP, ME_MD, FIG_DIR, COL, C1, C2, C3, CG


def split_gauss(x, mu, sl, sr):
    """Gaussian with width sl on the blue side and sr on the red side, height 1."""
    return np.where(x < mu, np.exp(-0.5 * ((x - mu) / sl) ** 2), np.exp(-0.5 * ((x - mu) / sr) ** 2))


def two_lines(x, A_d, mu_d, A_h, mu_h, sl, sr, c):
    """D and H lines with the same split-Gaussian shape (Eq. 14)."""
    return A_d * split_gauss(x, mu_d, sl, sr) + A_h * split_gauss(x, mu_h, sl, sr) + c


def two_symmetric(x, A_d, mu_d, A_h, mu_h, s, c):
    """Same with symmetric Gaussians, used to estimate the line-model error."""
    return A_d * np.exp(-0.5 * ((x - mu_d) / s) ** 2) + A_h * np.exp(-0.5 * ((x - mu_h) / s) ** 2) + c


ensure_data()
log = Log("03_isotope_shift")
seps, seps_sym, d_frac, runs = [], [], [], []
for i in range(1, 5):
    x, y = load(DATA_DIR / f"Diatorium_{i}.csv")
    m = (x > 655.5) & (x < 656.4)
    p, cov = curve_fit(two_lines, x[m], y[m], p0=[y.max(), 655.80, y.max() / 5, 655.97, 0.04, 0.06, 0], maxfev=20000)
    q, _ = curve_fit(two_symmetric, x[m], y[m], p0=[y.max(), 655.8, y.max() / 5, 655.97, 0.05, 0])
    seps.append(p[3] - p[1])
    seps_sym.append(q[3] - q[1])
    d_frac.append(p[0] / (p[0] + p[2]))        # same shape for both lines, so height ratio = area ratio
    runs.append((x[m], y[m], p))
    log(f"run {i}: D {p[1]:.3f} nm, H {p[3]:.3f} nm, separation {seps[-1]:.4f} nm "
        f"(symmetric fit {seps_sym[-1]:.4f} nm)")
seps = np.array(seps)
sep = seps.mean()
err_stat = seps.std(ddof=1) / np.sqrt(len(seps))
err_model = abs(sep - np.mean(seps_sym))       # difference between the two line models
err = np.hypot(err_stat, err_model)
lam_h = air_to_vac(BALMER[3])
expected = lam_h * (1 - (1 + ME_MD) / (1 + ME_MP))
log(f"separation {sep:.3f} +- {err_stat:.3f} (stat) +- {err_model:.3f} (line model) = {sep:.3f} +- {err:.3f} nm; "
    f"expected {expected:.3f} nm ({(sep - expected) / err:+.1f} sigma)")

# Eq. (3): mass ratio from the shift
r = 1 - sep / lam_h
md_me = 1 / (r * (1 + ME_MP) - 1)
ratio = md_me * ME_MP
dratio = md_me ** 2 * (1 + ME_MP) * err / lam_h * ME_MP
log(f"m_D/m_H = {ratio:.2f} +- {dratio:.2f} (true value {ME_MP / ME_MD:.3f})")
d_frac = np.array(d_frac)
log(f"deuterium fraction of the lamp: {d_frac.mean() * 100:.0f} % (equal emission of both isotopes assumed)")
log.save()

x, y, p = runs[2]                              # run 3 is shown in the report
fig, (ax, ax_res) = plt.subplots(2, 1, figsize=(COL, 3.0), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
xf = np.linspace(655.5, 656.4, 600)
ax.plot(x, y, ".", ms=2.5, color=C1, label="data (Diatorium_3)")
ax.plot(xf, two_lines(xf, *p), color="k", lw=0.8, label="two-line fit")
ax.plot(xf, p[0] * split_gauss(xf, p[1], p[4], p[5]) + p[6], color=C2, ls="--", lw=0.8, label=r"D$_\alpha$")
ax.plot(xf, p[2] * split_gauss(xf, p[3], p[4], p[5]) + p[6], color=C3, ls="--", lw=0.8, label=r"H$_\alpha$")
ax.set_ylabel("Intensity (a.u.)")
ax.legend(loc="upper right")
ax_res.plot(x, y - two_lines(x, *p), ".", ms=2, color=C1)
ax_res.axhline(0, color=CG, lw=0.6)
ax_res.set_ylabel("Residual")
ax_res.set_xlabel("Measured wavelength (nm)")
fig.align_ylabels()
fig.savefig(FIG_DIR / "fig6_isotope_shift.png")
