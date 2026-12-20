"""Width and separation of the Hg 576.96/579.07 nm doublet for different slit widths."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))

import numpy as np
from spectro import ensure_data, load, Log, DAY1

ensure_data()
log = Log("01_slit_width")
for path in sorted((DAY1 / "slit_cal").iterdir()):
    if "both" not in path.name:          # only scans with both slits at the same width are used
        continue
    w = float(path.name.split("mm")[0])
    x, y = load(path)
    y = y - np.median(y[:15])
    m = (x > 575.0) & (x < 577.75)       # first line of the doublet only
    xx, yy = x[m], y[m]
    peak = yy.max()
    above = np.where(yy > peak / 2)[0]
    if above[0] == 0 or above[-1] == len(yy) - 1:
        fwhm = np.nan                    # doublet merged, single-line width undefined
    else:
        def cross(j0, j1):               # linear interpolation of the half-maximum crossing
            return xx[j0] + (peak / 2 - yy[j0]) * (xx[j1] - xx[j0]) / (yy[j1] - yy[j0])
        fwhm = cross(above[-1], above[-1] + 1) - cross(above[0], above[0] - 1)
    valley = y[(x > 577.3) & (x < 578.4)].min() / peak
    log(f"both slits {w:.2f} mm: FWHM {fwhm:.3f} nm, valley/peak {valley:.2f}, max signal {y.max():.1f} a.u.")
log.save()
