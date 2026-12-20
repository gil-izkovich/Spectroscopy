# Atomic Spectroscopy

Analysis code for the atomic spectroscopy lab experiment.

We measured the emission spectra of several gas discharge lamps with a SPEX 1680 double monochromator and a photomultiplier. The wavelength scale was calibrated with seven Hg lines, and the system was characterized by its slit width, background noise and transfer function. From the Balmer lines we found the Rydberg constant, from the H/D isotope shift the deuteron to proton mass ratio, from the helium spectrum the singlet-triplet splitting, and from the rubidium spectrum the quantum defects. We also followed the sodium D lines while the lamp warmed up, and measured the spectrum of a phone screen.

## Requirements

Python 3 with numpy, scipy and matplotlib.

Run every script from this folder, for example:

```
python 02_hydrogen/rydberg_constant.py
```

or all of them in the order of the report:

```
python run_all.py
```

Each script prints its results and saves them to `results/<name>.txt`. Plots are saved under `results/figures/`.

The raw scans are text files with two columns, wavelength (nm) and signal (a.u.), recorded with a step of 0.02 nm. Set the environment variable `SPECTRO_DATA` to the folder that holds them.

## Structure

| Folder | Content |
|---|---|
| `common/` | Shared code used by all the scripts |
| `01_calibration/` | Hg wavelength calibration, slit width, line shape, background noise and transfer function |
| `02_hydrogen/` | Balmer lines and the Rydberg constant |
| `03_deuterium/` | H/D isotope shift and the mass ratio |
| `04_helium/` | He line identification and the singlet-triplet splitting |
| `05_rubidium/` | Rb lines and the quantum defects |
| `06_sodium/` | Na D lines during the lamp warm-up |
| `07_phone_screen/` | Phone screen spectra |
| `results/` | Text results of every script |
| `results/figures/` | Figures of the paper, named by their figure number |

## Scripts

| Script | What it does | Input | Output | In the paper |
|---|---|---|---|---|
| `common/spectro.py` | Shared tools: data loading, constants, the Gaussian line fit, reduced chi-square, air to vacuum conversion, and the Hg calibration that is applied to every measured wavelength (`calibrate()`, which also adds the instrument repeatability of 0.115 nm to the error) | Hg scan | | Eq. (11) |
| `common/lines.py` | Calibrated H and He line positions, used by more than one script | H and He scans | | |
| `01_calibration/hg_calibration.py` | Linear fit of the correction (literature minus measured wavelength) of the seven Hg lines | Hg scan, 400 to 580 nm | `results/01_hg_calibration.txt`, `results/figures/fig3_calibration.png` | Fig. 3, Eq. (11) |
| `01_calibration/slit_width.py` | Width of the Hg doublet lines (577.0 and 579.1 nm), the dip between them and the signal for every slit width | Hg doublet scans, one for each slit width | `results/01_slit_width.txt` | Sec. 4.1.2 |
| `01_calibration/line_shape.py` | Gaussian, Lorentzian and Voigt fits to six isolated lines and their reduced chi-square | Hg, He and Rb scans | `results/01_line_shape.txt` | Sec. 4.1.2 |
| `01_calibration/background_transfer.py` | Background noise and detection threshold, saturation level and dynamic range, and the transfer function H(λ) for 2500 to 3000 K | Scan with the lamp off and blackbody lamp scan, 400 to 800 nm | `results/01_background_transfer.txt`, `results/figures/fig4_transfer_function.png` | Fig. 4, Eqs. (12)-(13) |
| `02_hydrogen/rydberg_constant.py` | Fits the Balmer lines and fits Eq. (1) to their vacuum wavenumbers to find R_H | H scans, 408 to 550 and 654 to 658 nm | `results/02_rydberg_constant.txt`, `results/figures/fig5_hydrogen.png` | Fig. 5, Eq. (1) |
| `03_deuterium/isotope_shift.py` | Fits H-alpha and D-alpha with two split Gaussians in each of the four runs, gives the isotope shift, m_D/m_H and the deuterium fraction of the lamp | Four H-alpha / D-alpha scans, 654 to 658 nm, recorded by the lab instructor | `results/03_isotope_shift.txt`, `results/figures/fig6_isotope_shift.png` | Fig. 6, Eqs. (3), (14) |
| `04_helium/helium_lines.py` | Identifies the 14 He lines (8 singlet, 6 triplet) and compares them with the literature | He scan, 385 to 730 nm | `results/04_helium_lines.txt`, `results/figures/fig7_helium.png` | Fig. 7, Table I |
| `04_helium/exchange_splitting.py` | Singlet-triplet splitting of the He levels, and 2K of the 1s2p level by the Abramzon-Siegel method | He and H line positions | `results/04_exchange_splitting.txt` | Sec. 4.4, Eqs. (4)-(5) |
| `05_rubidium/quantum_defect.py` | Fits the Rb lines, compares them with the literature, finds the quantum defects and the potassium impurity lines | Rb scan, 415 to 800 nm | `results/05_rubidium_quantum_defect.txt` | Table II, Eq. (6) |
| `06_sodium/sodium_warmup.py` | Position, width and D2/D1 area ratio of the Na D lines at every warm-up time, the quantum defects and the Doppler width | Na scans, 588 to 590 nm, at 0, 30, 60, 120, 180, 300 and 600 s after switch-on | `results/06_sodium_warmup.txt`, `results/figures/fig8_sodium.png` | Fig. 8, Eq. (9) |
| `07_phone_screen/phone_spectra.py` | Peak and width of the blue, green and red bands of the phone screen | Phone screen scans, 1 mm slits | `results/07_phone_spectra.txt`, `results/figures/fig9_phone.png` | Fig. 9 |
| `run_all.py` | Runs all the scripts above in the order of the report | | everything in `results/` | |

## Order

Every script can be run on its own, since the Hg calibration is fitted automatically when it is needed. To get all the results, run `run_all.py`, or the scripts in the order of the table above.
