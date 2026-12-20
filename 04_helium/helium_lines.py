"""Identification of the 14 He lines (8 singlet, 6 triplet)
and their deviation from the literature."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import numpy as np
import matplotlib.pyplot as plt
from spectro import ensure_data, load, calibrate, Log, DAY2, FIG_DIR, COL, C1, C2, CG
from lines import helium_lines

ensure_data()
log = Log("04_helium_lines")
He = helium_lines()
for h in He:
    log(f"{h['st']} {h['tr']}: literature {h['lit']:.3f}, calibrated {h['lam']:.2f}({h['err'] * 100:.0f}) nm, "
        f"{(h['lam'] - h['lit']) / h['err']:+.1f} sigma")
dev = np.array([h["lam"] - h["lit"] for h in He])
log(f"{(dev > 0).sum()} of {len(dev)} lines above the literature, mean deviation {dev.mean():+.3f} nm")
log.save()

x, y = load(DAY2 / "Helium 385-730 nm")
fig, ax = plt.subplots(figsize=(COL, 2.6))
ax.plot(calibrate(x, with_repeatability=False)[0], np.maximum(y, 0.03), color=CG, lw=0.6)
ax.set_yscale("log")
ax.set_ylim(0.03, 300)
for h in He:
    xpos = h["lam"] + {412.081: -3.5, 414.376: 3.5}.get(h["lit"], 0)     # move two close labels apart
    ax.annotate(f"{h['lit']:.1f}", (xpos, max(h["A"] * 1.15, 0.06)), ha="center", fontsize=6, rotation=90,
                color=C1 if h["st"] == "S" else C2, xytext=(0, 2), textcoords="offset points", va="bottom")
ax.plot([], [], color=C1, label="singlet (parahelium)")
ax.plot([], [], color=C2, label="triplet (orthohelium)")
ax.legend(loc="upper left", handlelength=1)
ax.set_xlabel("Calibrated wavelength (nm)")
ax.set_ylabel("Intensity (a.u.)")
fig.savefig(FIG_DIR / "fig7_helium.png")
