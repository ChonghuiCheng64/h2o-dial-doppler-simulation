"""
Run the full pipeline in order.

If USE_RAYLEIGH_DOPPLER = False:
  01 → atmosphere profile
  02 → H2O cross-section LUT  (single-frequency, upper-bound ε_N)
  03 → Doppler shift model
  04 → error propagation
  05 → SNR / RRE
  06/07/11/13/14 → figures

Default manuscript configuration (USE_RAYLEIGH_DOPPLER = True in config.py):
  01 → atmosphere profile
  02 → H2O cross-section LUT
  02b→ Rayleigh-Doppler broadening correction  ← inserted
  03 → Doppler shift model
  04 → error propagation        (uses RD-corrected LUT)
  05 → SNR / RRE                (uses RD-corrected LUT)
  06/07/11/13/14 → figures      (uses RD-corrected LUT where applicable; writes semantic filenames)
"""

import importlib, sys
from pathlib import Path

ROOT = Path(__file__).parent.parent
sys.path.insert(0, str(Path(__file__).parent))  # scripts/
sys.path.insert(0, str(ROOT))                   # project root (for config.py)

import config

STEPS_SETUP = [
    "10_build_py4cats_full_lut",
]
STEPS_PRE  = [
    "01_make_atmosphere_profile",
    "02_load_h2o_cross_section",
]
STEPS_RD   = ["02b_rayleigh_doppler"]
STEPS_POST = [
    "03_doppler_shift_model",
    "04_error_propagation",
    "12_online_offline_contribution",
    "05_snr_rre",
    "06_plot_results",
    "07_plot_pt_sensitivity",
    "11_plot_global_surface_error",
    "13_plot_rayleigh_fraction_sensitivity",
    "14_plot_h2o_wide_absorption",
]

STEPS = STEPS_SETUP + STEPS_PRE + (STEPS_RD if config.USE_RAYLEIGH_DOPPLER else []) + STEPS_POST

print(f"\nRayleigh-Doppler broadening: {'ON' if config.USE_RAYLEIGH_DOPPLER else 'OFF'}")

for step in STEPS:
    print(f"\n{'='*60}")
    print(f"  {step}")
    print(f"{'='*60}")
    mod = importlib.import_module(step)
    mod.main()

print("\nPipeline complete.")
