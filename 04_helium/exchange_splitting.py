"""Singlet-triplet (exchange) splitting of the He levels, and
2K of the 1s2p level by the Abramzon-Siegel method (He nd->2p lines against H Balmer lines)."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import numpy as np
from spectro import ensure_data, air_to_vac, Log
from lines import helium_lines, hydrogen_lines

# NIST level energies (cm^-1)
LOWER = {"2^3S": 159855.974, "2^1S": 166277.440, "2^3P": 169087.0, "2^1P": 171134.897}
UPPER_NIST = {"3^3S": 183236.79, "3^1S": 184864.83, "3^3P": 185564.6, "3^1P": 186209.37, "3^3D": 186101.6,
              "3^1D": 186105.0, "4^3S": 190298.2, "4^1S": 190940.2, "4^3D": 191444.5, "4^1D": 191446.5}
# He line (literature nm) -> upper level, lower level
LEVELS = {388.865: ("3^3P", "2^3S"), 501.568: ("3^1P", "2^1S"), 706.519: ("3^3S", "2^3P"),
          728.135: ("3^1S", "2^1P"), 587.562: ("3^3D", "2^3P"), 667.815: ("3^1D", "2^1P"),
          471.314: ("4^3S", "2^3P"), 504.774: ("4^1S", "2^1P"), 447.148: ("4^3D", "2^3P"),
          492.193: ("4^1D", "2^1P")}
# nd -> 2p lines used for the Abramzon-Siegel method, by principal quantum number n
ND_LINES = {"singlet": {3: 667.815, 4: 492.193, 5: 438.793}, "triplet": {3: 587.562, 4: 447.148}}

ensure_data()
log = Log("04_exchange_splitting")
He = {h["lit"]: h for h in helium_lines()}

# upper-level energy = lower-level energy + measured vacuum wavenumber
E = {}
for lit, (up, low) in LEVELS.items():
    lam_cm = air_to_vac(He[lit]["lam"]) * 1e-7
    E[up] = (LOWER[low] + 1 / lam_cm, He[lit]["err"] / air_to_vac(He[lit]["lam"]) / lam_cm)
log("Exchange splitting E(singlet) - E(triplet):")
for n, l in ("3S", "3P", "3D", "4S", "4D"):
    (es, ds), (et, dt) = E[f"{n}^1{l}"], E[f"{n}^3{l}"]
    nist = UPPER_NIST[f"{n}^1{l}"] - UPPER_NIST[f"{n}^3{l}"]
    log(f"  {n}{l}: {es - et:.0f} +- {np.hypot(ds, dt):.0f} cm^-1 (NIST {nist:.0f})")

# Eq. (5): E = hc (1/lambda_He - 1/lambda_H), in cm^-1, vacuum wavelengths
H = hydrogen_lines()
mean = {}
log("Abramzon-Siegel energy differences (He nd->2p minus H Balmer line of the same n):")
for system, lines in ND_LINES.items():
    vals, errs = [], []
    for n, lit in lines.items():
        lhe, dhe = air_to_vac(He[lit]["lam"]), He[lit]["err"]
        lh, dh = air_to_vac(H[n]["lam"]), H[n]["err"]
        vals.append(1e7 / lhe - 1e7 / lh)
        errs.append(np.hypot(1e7 * dhe / lhe ** 2, 1e7 * dh / lh ** 2))
        log(f"  {system} {n}d: {vals[-1]:.0f} +- {errs[-1]:.0f} cm^-1")
    w = 1 / np.array(errs) ** 2
    mean[system] = (np.sum(w * vals) / np.sum(w), 1 / np.sqrt(np.sum(w)))
    log(f"  {system} weighted mean: {mean[system][0]:.0f} +- {mean[system][1]:.0f} cm^-1")
two_k = mean["triplet"][0] - mean["singlet"][0]
d_two_k = np.hypot(mean["triplet"][1], mean["singlet"][1])
log(f"2K(1s2p) = {two_k:.0f} +- {d_two_k:.0f} cm^-1 = {two_k * 1.239842e-4:.3f} eV "
    f"(NIST {LOWER['2^1P'] - LOWER['2^3P']:.0f} cm^-1)")
log.save()
