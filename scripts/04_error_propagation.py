"""
Direct Doppler-bias propagation:
  Δσ_D(z) = σ_on(ν_on + Δν, p(z), T(z)) - σ_off(ν_off + Δν, p(z), T(z))
  ε_N(z)  = Δσ_D/Δσ₀ - 1      (nominal-retrieval bias)
  C(z)    = Δσ₀/Δσ_D          (correction factor from nominal to Doppler-consistent)

Interpolates xs_on / xs_off arrays (stored vs offset in MHz) to the
specific Δν values from each Doppler scenario.

Outputs data/error_profiles.npz
"""

import sys, numpy as np
from pathlib import Path
sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"
sys.path.insert(0, str(ROOT))   # for config.py
import config


def interp_xs(xs_array, offsets_mhz, target_mhz):
    """
    Interpolate cross-section LUT along the offset axis.
    xs_array : (nz, n_offsets)
    Returns  : (nz,)
    """
    return np.array([np.interp(target_mhz, offsets_mhz, xs_array[j, :])
                     for j in range(xs_array.shape[0])])


def compute_error_profile(xs_on, xs_off, offsets_mhz, xs_on0, xs_off0, delta_nu_mhz):
    """Return epsilon_N(z), correction C(z), and shifted Delta sigma for one offset."""
    xs_on_D  = interp_xs(xs_on,  offsets_mhz, delta_nu_mhz)
    xs_off_D = interp_xs(xs_off, offsets_mhz, delta_nu_mhz)

    delta_sigma0 = xs_on0  - xs_off0
    delta_sigmaD = xs_on_D - xs_off_D

    # avoid division by zero at very high altitudes where Δσ → 0
    with np.errstate(divide="ignore", invalid="ignore"):
        correction = np.where(np.abs(delta_sigmaD) > 1e-40,
                              delta_sigma0 / delta_sigmaD,
                              np.nan)
        eps_N = np.where(np.abs(delta_sigma0) > 1e-40,
                         delta_sigmaD / delta_sigma0 - 1.0,
                         np.nan)

    return eps_N, correction, delta_sigmaD


def main():
    lut_file = ("h2o_cross_section_lut_rd.npz"
                if config.USE_RAYLEIGH_DOPPLER
                else "h2o_cross_section_lut.npz")
    print(f"LUT file: {lut_file}")
    lut = np.load(DATA / lut_file)
    dop = np.load(DATA / "doppler_cases.npz")
    atm = np.load(DATA / "atmosphere_profile.npz")

    xs_on       = lut["xs_on"]          # (nz, n_offsets)
    xs_off      = lut["xs_off"]
    offsets_mhz = lut["offsets_mhz"]   # MHz
    xs_on0      = lut["xs_on0"]         # (nz,)  nominal
    xs_off0     = lut["xs_off0"]
    delta_sigma0 = lut["delta_sigma0"]  # (nz,)
    alt_km      = lut["altitude_km"]

    ab_v         = dop["ab_v"]
    ab_alpha_deg = dop["ab_alpha_deg"]
    ab_mhz       = dop["ab_delta_nu_mhz"]   # (n_v, n_alpha)

    sb_theta_mrad = dop["sb_theta_mrad"]
    sb_mhz        = dop["sb_delta_nu_mhz"]  # (1, n_theta)  → squeeze below
    sb_mhz        = sb_mhz.squeeze()        # (n_theta,)

    nz = len(alt_km)

    # ---- airborne: shape (n_v, n_alpha, nz) ---------------------------------
    nv_ab = len(ab_v)
    na_ab = len(ab_alpha_deg)
    ab_eps_N  = np.zeros((nv_ab, na_ab, nz))
    ab_corr   = np.zeros((nv_ab, na_ab, nz))
    ab_dsgD   = np.zeros((nv_ab, na_ab, nz))

    for i in range(nv_ab):
        for j in range(na_ab):
            dnu = ab_mhz[i, j]
            eps, corr, dsg = compute_error_profile(
                xs_on, xs_off, offsets_mhz, xs_on0, xs_off0, dnu)
            ab_eps_N[i, j, :] = eps
            ab_corr[i, j, :]  = corr
            ab_dsgD[i, j, :]  = dsg

    # ---- spaceborne: shape (n_theta, nz) ------------------------------------
    nt_sb = len(sb_theta_mrad)
    sb_eps_N = np.zeros((nt_sb, nz))
    sb_corr  = np.zeros((nt_sb, nz))
    sb_dsgD  = np.zeros((nt_sb, nz))

    for k in range(nt_sb):
        dnu = float(sb_mhz[k])
        eps, corr, dsg = compute_error_profile(
            xs_on, xs_off, offsets_mhz, xs_on0, xs_off0, dnu)
        sb_eps_N[k, :] = eps
        sb_corr[k, :]  = corr
        sb_dsgD[k, :]  = dsg

    # ---- summary stats -------------------------------------------------------
    alt_mask_ab = alt_km <= 12.0
    alt_mask_sb = alt_km <= 16.0

    print("AIRBORNE max |ε_N| (%) per scenario, 0–12 km:")
    for i, v in enumerate(ab_v):
        for j, a in enumerate(ab_alpha_deg):
            m = np.nanmax(np.abs(ab_eps_N[i, j, alt_mask_ab])) * 100
            print(f"  v={v:.0f} m/s, α={a}°  →  {m:.3f} %")

    print("\nSPACEBORNE max |ε_N| (%) per scenario, 0–16 km:")
    for k, th in enumerate(sb_theta_mrad):
        m = np.nanmax(np.abs(sb_eps_N[k, alt_mask_sb])) * 100
        print(f"  θ={th} mrad  →  {m:.3f} %")

    np.savez(
        DATA / "error_profiles.npz",
        altitude_km      = alt_km,
        delta_sigma0     = delta_sigma0,
        # airborne
        ab_v             = ab_v,
        ab_alpha_deg     = ab_alpha_deg,
        ab_eps_N         = ab_eps_N,      # (n_v, n_alpha, nz)
        ab_corr          = ab_corr,
        ab_delta_sigmaD  = ab_dsgD,
        ab_delta_nu_mhz  = ab_mhz,
        # spaceborne
        sb_theta_mrad    = sb_theta_mrad,
        sb_eps_N         = sb_eps_N,      # (n_theta, nz)
        sb_corr          = sb_corr,
        sb_delta_sigmaD  = sb_dsgD,
        sb_delta_nu_mhz  = sb_mhz,
    )
    print("\nSaved error_profiles.npz")


if __name__ == "__main__":
    main()
