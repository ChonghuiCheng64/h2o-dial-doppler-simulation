# h2o-dial-doppler-simulation

Reproducible simulation code for the manuscript "Simulation Study on the Impact of Platform-Motion-Induced Doppler Shift on Water Vapor DIAL Profiling".

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20319762.svg)](https://doi.org/10.5281/zenodo.20319762)

This repository contains the code, configuration files, current manuscript figures, and small derived data products needed to reproduce the analysis workflow. Large simulation data files are archived separately on Zenodo (see **Data** section below).

## Data

The large simulation datasets supporting this study are permanently archived on Zenodo:

> Cheng, C. (2026). *Simulation data for: Simulation Study on the Impact of Platform-Motion-Induced Doppler Shift on Water Vapor DIAL Profiling* [Data set]. Zenodo. https://doi.org/10.5281/zenodo.20319762

The Zenodo archive includes:

- `data/py4cats_full_lut/h2o_py4cats_full_xs_float32.npy` (~3.3 GB) — full high-resolution Py4CAtS absorption cross-section LUT
- `data/era5_pressure_levels_monthly_2024_1deg.nc` — ERA5 monthly pressure-level data (2024, 1°)
- `data/era5_surface_monthly_2024_1deg.nc` — ERA5 monthly surface data (2024, 1°)
- `data/CAL_LID_L2_05kmAPro-Standard-V4-51.2022-06-12T06-14-27ZD_Subset.hdf` — CALIPSO subset
- Small derived `.npz`, `.csv`, and `.txt` products used by the manuscript scripts

Download and place these files under the `data/` directory before running the full pipeline.

## Contents

- `config.py`: shared simulation constants and paths.
- `scripts/`: analysis and plotting scripts, including `run_all.py`.
- `data/`: small input and derived data files (large files available on Zenodo).
- `data/py4cats_validation/`: small high-resolution Py4CAtS validation LUT used for the pressure-temperature sensitivity check.
- `data/py4cats_full_lut/h2o_py4cats_full_lut_axes.npz`: axes metadata for the full Py4CAtS LUT.
- `figures/`: current manuscript figures.

## Regenerating Large Data from Scratch

If you prefer to regenerate the large data files rather than downloading from Zenodo:

**Full Py4CAtS LUT** (~3.3 GB):
```bash
python scripts/10_build_py4cats_full_lut.py
```
Requires Py4CAtS and HITRAN line data.

**ERA5 data**: The global diagnostic scripts download ERA5 data directly:
```bash
python scripts/15_plot_global_6km_error.py
python scripts/11_plot_global_surface_error.py
```
Requires a configured Copernicus Climate Data Store account and `.cdsapirc` file. The scripts use ERA5 monthly means for 2024 on a 1-degree grid.

## Environment

Create a Python environment and install the listed packages:

```bash
python -m venv .venv
.venv\Scripts\python -m pip install -r requirements.txt
```

Py4CAtS is required to regenerate the high-resolution absorption cross-section LUT and wide-spectrum figure data. Install Py4CAtS separately following its official instructions if it is not available from your package index.

## Reproduce the Manuscript Pipeline

After the full Py4CAtS LUT and ERA5 inputs are available, run:

```bash
python scripts/run_all.py
```

The default configuration uses the Rayleigh-Doppler broadened effective online cross section.

## Notes

All paths in the code are relative to the project root through `config.py`. Local absolute paths, reference PDFs, virtual environments, old-version figures, and context backups are intentionally excluded.
