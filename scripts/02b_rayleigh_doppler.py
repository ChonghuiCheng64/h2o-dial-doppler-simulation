"""Apply optional Rayleigh-Doppler broadening to the online cross section."""

import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d

from h2o_lut import load_h2o_lut, interpolate_spectrum_pt

sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"
sys.path.insert(0, str(ROOT))

C_M_PER_S = 2.99792458e8
C_CM_PER_S = 2.99792458e10
R_GAS = 8.314
M_AIR = 0.02897

W_ON_CM1 = 12151.8102
OFFSET_STEP_MHZ = 1.0
WIDE_MHZ = 3500


def rd_sigma_mhz(nu0_cm1, temperature_k):
    """One-sigma Rayleigh-Doppler spectral width in MHz."""
    nu0_hz = nu0_cm1 * C_CM_PER_S
    return (2.0 * nu0_hz / C_M_PER_S) * np.sqrt(
        R_GAS * temperature_k / M_AIR) / 1e6


def main():
    atm = np.load(DATA / "atmosphere_profile.npz")
    alt_km = atm["altitude_km"]
    atm_pre = atm["pressure_Pa"]
    atm_tem = atm["temperature_K"]
    nz = len(alt_km)

    std_lut = np.load(DATA / "h2o_cross_section_lut.npz")
    offsets_mhz = std_lut["offsets_mhz"]
    xs_off = std_lut["xs_off"]
    xs_off0 = std_lut["xs_off0"]
    n_offsets = len(offsets_mhz)

    lut_mat, wn_full, pre_full, tem_full, source = load_h2o_lut(require_py4cats=True)
    print(f"Raw LUT source: {source}")
    print(f"Raw LUT: {lut_mat.shape}; Wn {wn_full[0]:.4f}-{wn_full[-1]:.4f} cm^-1")

    wide_mhz = np.arange(-WIDE_MHZ, WIDE_MHZ + 1e-9, OFFSET_STEP_MHZ)
    wide_cm1 = wide_mhz * 1e6 / C_CM_PER_S
    wn_wide = W_ON_CM1 + wide_cm1

    central_mask = (
        (wide_mhz >= offsets_mhz[0] - 1e-9) &
        (wide_mhz <= offsets_mhz[-1] + 1e-9)
    )
    if np.count_nonzero(central_mask) != n_offsets:
        raise RuntimeError("Wide-grid central slice does not match offset grid.")
    zero_idx = int(np.argmin(np.abs(wide_mhz)))

    atm_pre_q = np.clip(atm_pre, pre_full.min(), pre_full.max())
    atm_tem_q = np.clip(atm_tem, tem_full.min(), tem_full.max())

    xs_on_rd = np.zeros((nz, n_offsets), dtype=float)
    xs_on0_rd = np.zeros(nz, dtype=float)

    print(f"\nApplying Rayleigh-Doppler broadening ({nz} altitude layers):")
    for iz in range(nz):
        p = atm_pre_q[iz]
        t = atm_tem_q[iz]

        xs_wide = interpolate_spectrum_pt(
            lut_mat, pre_full, tem_full, wn_full, p, t, wn_wide)

        sigma_idx = rd_sigma_mhz(W_ON_CM1, t) / OFFSET_STEP_MHZ
        xs_rd = gaussian_filter1d(xs_wide, sigma=sigma_idx, mode="nearest")

        xs_on_rd[iz, :] = xs_rd[central_mask]
        xs_on0_rd[iz] = xs_rd[zero_idx]

        if iz % 10 == 0:
            sigma_mhz = sigma_idx * OFFSET_STEP_MHZ
            print(f"  z = {alt_km[iz]:5.1f} km  T = {t:5.1f} K  "
                  f"sigma_RD = {sigma_mhz:.1f} MHz  "
                  f"(FWHM = {2.355 * sigma_mhz:.0f} MHz)")

    delta_sigma0_rd = xs_on0_rd - xs_off0

    out_path = DATA / "h2o_cross_section_lut_rd.npz"
    np.savez(
        out_path,
        altitude_km=alt_km,
        offsets_mhz=offsets_mhz,
        offsets_cm1=offsets_mhz * 1e6 / C_CM_PER_S,
        xs_on=xs_on_rd,
        xs_off=xs_off,
        xs_on0=xs_on0_rd,
        xs_off0=xs_off0,
        delta_sigma0=delta_sigma0_rd,
        w_on_cm1=np.array(W_ON_CM1),
        w_off_cm1=std_lut["w_off_cm1"],
    )
    print(f"\nSaved {out_path.name}")

    std_ds0 = std_lut["delta_sigma0"]
    print("\nRD broadening effect on delta_sigma0:")
    print(f"  {'Alt':>4s}  {'delta_sigma0':>14s}  {'RD':>14s}  {'pct':>8s}")
    for z_km in [0, 2, 4, 6, 8, 10, 12]:
        iz = int(np.argmin(np.abs(alt_km - z_km)))
        ds0 = float(std_ds0[iz])
        ds0_rd = float(delta_sigma0_rd[iz])
        pct = (ds0_rd - ds0) / np.abs(ds0) * 100.0 if np.abs(ds0) > 1e-40 else np.nan
        print(f"  {z_km:4d}  {ds0:14.4e}  {ds0_rd:14.4e}  {pct:+8.3f}")


if __name__ == "__main__":
    main()
