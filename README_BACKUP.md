# Submission Backup: H2O DIAL Doppler-Shift Manuscript

Backup date: 2026-05-18

This directory is a submission-oriented backup for the manuscript "Simulation Study on the Impact of Platform-Motion-Induced Doppler Shift on Water Vapor DIAL Profiling".

Unlike the GitHub-ready package, this backup includes selected large data files needed to reproduce the current manuscript figures without rebuilding every intermediate product from scratch.

## Included

- Code and configuration:
  - `config.py`
  - `requirements.txt`
  - `scripts/`
- Current figures:
  - `figures/`
- Active manuscript materials:
  - `paper/Basic Papers/Manuscript for Doppler Shift of DIAL.md`
  - `paper/Basic Papers/Cover Letter for Doppler Shift of DIAL.md`
  - `paper/project_manuscript/manuscript/`
- Output/conversion artifacts:
  - `outputs/`
- Key data:
  - `data/py4cats_full_lut/h2o_py4cats_full_xs_float32.npy`
  - `data/py4cats_full_lut/h2o_py4cats_full_lut_axes.npz`
  - `data/py4cats_validation/`
  - `data/py4cats_wide_spectrum/`
  - `data/era5_pressure_levels_monthly_2024_1deg.nc`
  - `data/era5_surface_monthly_2024_1deg.nc`
  - `data/CAL_LID_L2_05kmAPro-Standard-V4-51.2022-06-12T06-14-27ZD_Subset.hdf`
  - small derived `.npz`, `.csv`, and `.txt` products used by the manuscript scripts.

## Deliberately Excluded

- The lower-resolution MATLAB LUT `data/c03Lookuptable_H2O_Half.mat`.
- Virtual environment `.venv/`.
- Reference PDFs and non-code literature folders.
- Old-version figures and old manuscript folders.
- Context backups and chat backup notes.
- Local credentials such as `.cdsapirc`.

## Reuse

From this backup root, the manuscript simulation pipeline can be run with:

```bash
python scripts/run_all.py
```

The included full Py4CAtS LUT should allow the current high-resolution cross-section calculations to be reproduced without rebuilding the LUT first. ERA5 2024 pressure-level and surface monthly files are included for the global diagnostics.
