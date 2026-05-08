"""Diagnose online-only and offline-only Doppler-shift contributions.

This supplementary diagnostic separates the first-order retrieval error into
three calculations:

  full shift    : sigma_on(nu_on + dnu) - sigma_off(nu_off + dnu)
  online-only   : sigma_on(nu_on + dnu) - sigma_off(nu_off)
  offline-only  : sigma_on(nu_on)       - sigma_off(nu_off + dnu)

The calculation uses the same LUT selected by config.USE_RAYLEIGH_DOPPLER and
summarizes the maximum |epsilon_N| over the altitude ranges used in the main
text. Outputs are intended for Supplementary Table S1.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"
sys.path.insert(0, str(ROOT))
import config  # noqa: E402


def interp_xs(xs_array: np.ndarray, offsets_mhz: np.ndarray, target_mhz: float) -> np.ndarray:
    """Interpolate cross sections along the Doppler-offset axis."""
    return np.array([
        np.interp(target_mhz, offsets_mhz, xs_array[j, :])
        for j in range(xs_array.shape[0])
    ])


def max_abs_eps(
    xs_on: np.ndarray,
    xs_off: np.ndarray,
    offsets_mhz: np.ndarray,
    xs_on0: np.ndarray,
    xs_off0: np.ndarray,
    delta_nu_mhz: float,
    altitude_mask: np.ndarray,
) -> tuple[float, float, float]:
    """Return full, online-only, and offline-only max |epsilon_N| in percent."""
    xs_on_d = interp_xs(xs_on, offsets_mhz, delta_nu_mhz)
    xs_off_d = interp_xs(xs_off, offsets_mhz, delta_nu_mhz)
    delta_sigma0 = xs_on0 - xs_off0

    with np.errstate(divide="ignore", invalid="ignore"):
        eps_full = delta_sigma0 / (xs_on_d - xs_off_d) - 1.0
        eps_online_only = delta_sigma0 / (xs_on_d - xs_off0) - 1.0
        eps_offline_only = delta_sigma0 / (xs_on0 - xs_off_d) - 1.0

    return tuple(
        float(np.nanmax(np.abs(eps[altitude_mask])) * 100.0)
        for eps in (eps_full, eps_online_only, eps_offline_only)
    )


def make_row(
    label: str,
    platform: str,
    delta_nu_mhz: float,
    altitude_range: str,
    values: tuple[float, float, float],
) -> dict[str, str]:
    full, online_only, offline_only = values
    fraction = offline_only / full * 100.0 if full else np.nan
    return {
        "case": label,
        "platform": platform,
        "delta_nu_mhz": f"{delta_nu_mhz:.3f}",
        "altitude_range_km": altitude_range,
        "full_shift_max_abs_epsilon_N_percent": f"{full:.6f}",
        "online_only_max_abs_epsilon_N_percent": f"{online_only:.6f}",
        "offline_only_max_abs_epsilon_N_percent": f"{offline_only:.6f}",
        "offline_only_fraction_of_full_percent": f"{fraction:.3f}",
    }


def main() -> None:
    lut_file = (
        "h2o_cross_section_lut_rd.npz"
        if config.USE_RAYLEIGH_DOPPLER
        else "h2o_cross_section_lut.npz"
    )
    lut = np.load(DATA / lut_file)
    dop = np.load(DATA / "doppler_cases.npz")

    altitude_km = lut["altitude_km"]
    offsets_mhz = lut["offsets_mhz"]
    xs_on = lut["xs_on"]
    xs_off = lut["xs_off"]
    xs_on0 = lut["xs_on0"]
    xs_off0 = lut["xs_off0"]

    ab_v = dop["ab_v"]
    ab_alpha = dop["ab_alpha_deg"]
    ab_dnu = dop["ab_delta_nu_mhz"]
    sb_theta = dop["sb_theta_mrad"]
    sb_dnu = dop["sb_delta_nu_mhz"].squeeze()

    mask_ab = altitude_km <= 12.0
    mask_sb = altitude_km <= 16.0

    rows: list[dict[str, str]] = []

    # Nominal airborne case used in the main text discussion.
    i_nom = int(np.where(ab_v == 120.0)[0][0])
    j_nom = int(np.where(ab_alpha == 1.0)[0][0])
    dnu = float(ab_dnu[i_nom, j_nom])
    rows.append(make_row(
        "Nominal airborne (v=120 m s^-1, alpha=1 deg)",
        "airborne",
        dnu,
        "0-12",
        max_abs_eps(xs_on, xs_off, offsets_mhz, xs_on0, xs_off0, dnu, mask_ab),
    ))

    # Airborne scenario with maximum full-shift response.
    airborne_records = []
    for i, v in enumerate(ab_v):
        for j, alpha in enumerate(ab_alpha):
            dnu = float(ab_dnu[i, j])
            values = max_abs_eps(
                xs_on, xs_off, offsets_mhz, xs_on0, xs_off0, dnu, mask_ab)
            airborne_records.append((values[0], v, alpha, dnu, values))
    _, v_worst, alpha_worst, dnu_worst, values_worst = max(
        airborne_records, key=lambda item: item[0])
    rows.append(make_row(
        f"Airborne maximum over sweep (v={v_worst:.0f} m s^-1, alpha={alpha_worst:g} deg)",
        "airborne",
        dnu_worst,
        "0-12",
        values_worst,
    ))

    # Representative spaceborne case used for the global near-surface map.
    k_rep = int(np.where(sb_theta == 0.1)[0][0])
    dnu = float(sb_dnu[k_rep])
    rows.append(make_row(
        "Representative spaceborne (theta=0.1 mrad)",
        "spaceborne",
        dnu,
        "0-16",
        max_abs_eps(xs_on, xs_off, offsets_mhz, xs_on0, xs_off0, dnu, mask_sb),
    ))

    # Spaceborne pointing-offset case with maximum full-shift response.
    spaceborne_records = []
    for k, theta in enumerate(sb_theta):
        dnu = float(sb_dnu[k])
        values = max_abs_eps(
            xs_on, xs_off, offsets_mhz, xs_on0, xs_off0, dnu, mask_sb)
        spaceborne_records.append((values[0], theta, dnu, values))
    _, theta_worst, dnu_worst, values_worst = max(
        spaceborne_records, key=lambda item: item[0])
    rows.append(make_row(
        f"Spaceborne maximum over sweep (theta={theta_worst:g} mrad)",
        "spaceborne",
        dnu_worst,
        "0-16",
        values_worst,
    ))

    csv_path = DATA / "online_offline_contribution_summary.csv"
    fieldnames = list(rows[0].keys())
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    npz_path = DATA / "online_offline_contribution_summary.npz"
    np.savez(
        npz_path,
        rayleigh_doppler=np.array(config.USE_RAYLEIGH_DOPPLER),
        lut_file=np.array(lut_file),
        rows=np.array(rows, dtype=object),
    )

    print(f"LUT file: {lut_file}")
    print(f"Saved {csv_path}")
    print(f"Saved {npz_path}")
    for row in rows:
        print(
            f"{row['case']}: full={row['full_shift_max_abs_epsilon_N_percent']}%, "
            f"online-only={row['online_only_max_abs_epsilon_N_percent']}%, "
            f"offline-only={row['offline_only_max_abs_epsilon_N_percent']}% "
            f"({row['offline_only_fraction_of_full_percent']}% of full)"
        )


if __name__ == "__main__":
    main()
