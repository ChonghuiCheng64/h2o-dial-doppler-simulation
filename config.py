# config.py
# User-configurable switches for the H2O DIAL simulation pipeline.

USE_RAYLEIGH_DOPPLER = True
"""
Set to True to apply Rayleigh-Doppler (RD) spectral broadening correction.

Physics
-------
Molecular thermal motion broadens the backscattered Rayleigh spectrum.
The standard deviation (MHz) at temperature T is:
    σ_RD(z) = (2ν₀/c) · √(R·T(z)/M_air)  / 1e6
  ≈ 696 MHz at surface (T=288 K),  FWHM ≈ 1640 MHz
  ≈ 608 MHz at 12 km  (T=220 K),   FWHM ≈ 1430 MHz

This is comparable to the H₂O line width at altitude (≥8 km), so the
effective on-line cross section σ_on_eff = σ_on ⊗ G_RD is flatter than
the single-frequency value.  Consequence: ε_N magnitudes are reduced;
the single-frequency pipeline gives an upper-bound estimate.

Pipeline impact when True
-------------------------
  - run_all.py inserts step 02b_rayleigh_doppler after step 02
  - Steps 04, 05, 06 load  h2o_cross_section_lut_rd.npz  instead of
    h2o_cross_section_lut.npz

When False
----------
  - Standard single-frequency approximation (faster, upper-bound sensitivity).
"""
