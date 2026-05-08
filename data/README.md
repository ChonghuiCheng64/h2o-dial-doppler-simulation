# Data Directory

This directory is intentionally empty in the public GitHub repository.

The simulation scripts write generated data products here, including:

- atmosphere profiles
- Py4CAtS H2O cross-section lookup tables
- Rayleigh-Doppler corrected lookup tables
- Doppler-shift scenario tables
- retrieval-error profiles
- ERA5-derived global near-surface maps
- diagnostic `.npz` and `.csv` files

Large generated files are excluded from Git. Run `python scripts/run_all.py` from the repository root to regenerate the main workflow products.
