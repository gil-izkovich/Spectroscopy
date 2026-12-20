"""Rb line positions, quantum defects and the potassium impurity lines."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import numpy as np
from spectro import ensure_data, load, fit_line, calibrate, air_to_vac, Log, DAY2, R_INF, U_ME

E_5P12, E_5P32, E_ION = 12578.950, 12816.545, 33690.81      # NIST energies (cm^-1)
R_RB = R_INF * 1e-2 / (1 + 1 / (85.4678 * U_ME))           # Rydberg constant for Rb (cm^-1)
# literature air wavelength (nm), start guess, upper level, n, lower-level energy (cm^-1)
RB_LINES = [(794.760, 795.02, "5P1/2", 5, 0.0), (780.027, 780.10, "5P3/2", 5, 0.0),
            (421.553, 420.99, "6P1/2", 6, 0.0), (420.180, 419.61, "6P3/2", 6, 0.0),
            (761.893, 761.90, "5D3/2", 5, E_5P12), (775.944, 775.93, "5D5/2", 5, E_5P32),
            (620.631, 620.38, "6D3/2", 6, E_5P12), (629.833, 629.71, "6D5/2", 6, E_5P32),
            (728.000, 728.03, "7S1/2", 7, E_5P12), (740.817, 740.71, "7S1/2", 7, E_5P32),
            (607.076, 606.77, "8S1/2", 8, E_5P12), (615.960, 615.77, "8S1/2", 8, E_5P32)]
K_LINES = [(766.490, 766.61), (769.896, 770.11)]          # potassium D lines: literature, start guess

ensure_data()
log = Log("05_rubidium_quantum_defect")
x, y = load(DAY2 / "Rubidium 415-800 nm")
for lit, guess, level, n, e_low in RB_LINES:
    f = fit_line(x, y, guess, 0.5 if guess < 779 else 1.0)
    lam, err = calibrate(f["mu"], f["dmu"])
    lam, err = lam[0], err[0]
    e_up = e_low + 1 / (air_to_vac(lam) * 1e-7)              # upper-level energy (cm^-1)
    delta = n - np.sqrt(R_RB / (E_ION - e_up))
    log(f"{level}: literature {lit:.3f}, calibrated {lam:.2f}({err * 100:.0f}) nm, "
        f"{(lam - lit) / err:+.1f} sigma, quantum defect {delta:.3f}")
for lit, guess in K_LINES:
    f = fit_line(x, y, guess)
    lam, err = calibrate(f["mu"], f["dmu"])
    log(f"impurity line {lam[0]:.2f} +- {err[0]:.2f} nm = potassium D line {lit:.3f} nm")
log.save()
