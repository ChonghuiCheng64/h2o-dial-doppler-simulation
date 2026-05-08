"""Extract H2O cross sections along the atmosphere profile.

The active production LUT is the Py4CAtS full-range high-resolution LUT built
by scripts/10_build_py4cats_full_lut.py. The output file keeps the legacy name
used by downstream scripts.

Outputs
-------
data/h2o_cross_section_lut.npz
"""

import sys
from pathlib import Path

import numpy as np

from h2o_lut import load_h2o_lut, interpolate_spectrum_pt

sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"

C_CM_PER_S = 2.99792458e10
W_ON_CM1 = 12151.8102
W_OFF_CM1 = 12153.976
OFFSET_MAX_MHZ = 200.0
OFFSET_STEP_MHZ = 1.0


def mhz_to_cm1(freq_mhz):
    return freq_mhz * 1e6 / C_CM_PER_S


def load_lut():
    lut, wn, pre, tem, source = load_h2o_lut(require_py4cats=True)
    print(f"LUT source: {source}")
    print(f"LUT shape: {lut.shape}  (Pre x Tem x Wn)")
    print(f"Wavenumber range: {wn.min():.4f} to {wn.max():.4f} cm-1 "
          f"({wn.size} points, median step {np.median(np.diff(wn)):.6g} cm-1)")
    print(f"Pressure range  : {pre.min():.1f} to {pre.max():.1f} Pa")
    print(f"Temperature range: {tem.min():.1f} to {tem.max():.1f} K")
    return lut, wn, pre, tem


def extract_xs(lut, wn_axis, pre_axis, tem_axis, atm_pre, atm_tem, offsets_cm1):
    """Return online/offline cross sections for each altitude and offset."""
    nz = len(atm_pre)
    n_offsets = len(offsets_cm1)

    pre_q = np.clip(atm_pre, pre_axis.min(), pre_axis.max())
    tem_q = np.clip(atm_tem, tem_axis.min(), tem_axis.max())

    xs_on = np.zeros((nz, n_offsets), dtype=float)
    xs_off = np.zeros((nz, n_offsets), dtype=float)

    wn_on_shifted = W_ON_CM1 + offsets_cm1
    wn_off_shifted = W_OFF_CM1 + offsets_cm1

    for iz in range(nz):
        xs_on[iz, :] = interpolate_spectrum_pt(
            lut, pre_axis, tem_axis, wn_axis,
            pre_q[iz], tem_q[iz], wn_on_shifted)
        xs_off[iz, :] = interpolate_spectrum_pt(
            lut, pre_axis, tem_axis, wn_axis,
            pre_q[iz], tem_q[iz], wn_off_shifted)

    return xs_on, xs_off


def main():
    atm = np.load(DATA / "atmosphere_profile.npz")
    atm_pre = atm["pressure_Pa"]
    atm_tem = atm["temperature_K"]
    alt_km = atm["altitude_km"]

    lut, wn, pre, tem = load_lut()

    offsets_mhz = np.arange(
        -OFFSET_MAX_MHZ, OFFSET_MAX_MHZ + 1e-9, OFFSET_STEP_MHZ)
    offsets_cm1 = mhz_to_cm1(offsets_mhz)

    print(f"\nOffset range: +/-{OFFSET_MAX_MHZ} MHz ({len(offsets_mhz)} points)")
    print(f"Offset in wavenumber: +/-{offsets_cm1.max():.6f} cm-1")

    xs_on, xs_off = extract_xs(
        lut, wn, pre, tem, atm_pre, atm_tem, offsets_cm1)

    izero = len(offsets_mhz) // 2
    xs_on0 = xs_on[:, izero]
    xs_off0 = xs_off[:, izero]
    delta_sigma0 = xs_on0 - xs_off0

    iz10 = int(np.argmin(np.abs(alt_km - 10.0)))
    print(f"\nNominal delta_sigma at surface: {delta_sigma0[0]:.4e} cm^2")
    print(f"Nominal delta_sigma at 10 km  : {delta_sigma0[iz10]:.4e} cm^2")

    out_path = DATA / "h2o_cross_section_lut.npz"
    np.savez(
        out_path,
        altitude_km=alt_km,
        offsets_mhz=offsets_mhz,
        offsets_cm1=offsets_cm1,
        xs_on=xs_on,
        xs_off=xs_off,
        xs_on0=xs_on0,
        xs_off0=xs_off0,
        delta_sigma0=delta_sigma0,
        w_on_cm1=np.array(W_ON_CM1),
        w_off_cm1=np.array(W_OFF_CM1),
    )
    print(f"Saved {out_path.name}")


if __name__ == "__main__":
    main()
