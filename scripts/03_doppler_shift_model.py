"""
Compute platform-motion-induced Doppler frequency shifts for airborne and
spaceborne scenarios.

Airborne:  Δν = 2 · v · sin(α) / c · ν₀
Spaceborne: Δν = 2 · v · θ / c · ν₀   (small-angle approximation)

Outputs data/doppler_cases.npz
"""

import numpy as np
from pathlib import Path

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"

C_M_PER_S  = 2.99792458e8       # m/s
C_CM_PER_S = 2.99792458e10      # cm/s

W_ON_CM1 = 12151.8102           # cm⁻¹  (H2O line peak at surface P reference)
NU0_HZ   = W_ON_CM1 * C_CM_PER_S   # Hz

# ---- scenario parameters --------------------------------------------------
AIRBORNE = {
    "v_m_per_s"    : np.array([50.0, 100.0, 120.0, 150.0, 200.0, 250.0]),   # aircraft speed  m/s
    "alpha_deg"    : np.array([0.5, 1.0, 2.0, 5.0]),    # attitude/pointing angle  deg
    "alt_km"       : np.array([3.0, 6.0, 8.0, 10.0, 12.0]),  # flight altitude  km  (for context)
}

SPACEBORNE = {
    "v_m_per_s"    : np.array([7000.0]),                # satellite speed  m/s
    "theta_mrad"   : np.array([0.01, 0.05, 0.1, 0.2]), # pointing error  mrad
}
# ---------------------------------------------------------------------------


def airborne_doppler(v_m_per_s, alpha_deg):
    """
    Returns Δν in Hz and in cm⁻¹ for all combinations of v and alpha.
    Shapes: (n_v, n_alpha)
    """
    alpha_rad = np.deg2rad(alpha_deg)
    v_los = v_m_per_s[:, None] * np.sin(alpha_rad)[None, :]  # (n_v, n_alpha)
    delta_nu_hz = 2.0 * v_los * NU0_HZ / C_M_PER_S
    delta_nu_cm1 = delta_nu_hz / C_CM_PER_S
    delta_nu_mhz = delta_nu_hz / 1e6
    return delta_nu_hz, delta_nu_cm1, delta_nu_mhz


def spaceborne_doppler(v_m_per_s, theta_mrad):
    """
    Returns Δν in Hz and in cm⁻¹ for all combinations of v and θ.
    Shapes: (n_v, n_theta)
    """
    theta_rad = theta_mrad * 1e-3
    v_los = v_m_per_s[:, None] * theta_rad[None, :]
    delta_nu_hz = 2.0 * v_los * NU0_HZ / C_M_PER_S
    delta_nu_cm1 = delta_nu_hz / C_CM_PER_S
    delta_nu_mhz = delta_nu_hz / 1e6
    return delta_nu_hz, delta_nu_cm1, delta_nu_mhz


def print_table(label, rows, cols, values_mhz, row_name, col_name):
    print(f"\n{label}  Δν (MHz)")
    header = f"{'':>10s}" + "".join(f"{c:>12.4g}" for c in cols)
    print(f"  {col_name:>8s} →   " + "  ".join(f"{c:>10.4g}" for c in cols))
    print(f"  {row_name:>8s} ↓")
    for i, r in enumerate(rows):
        row_str = "  ".join(f"{values_mhz[i, j]:>10.4f}" for j in range(len(cols)))
        print(f"  {r:>10.4g}   {row_str}")


def main():
    ab = AIRBORNE
    sb = SPACEBORNE

    ab_hz, ab_cm1, ab_mhz = airborne_doppler(ab["v_m_per_s"], ab["alpha_deg"])
    sb_hz, sb_cm1, sb_mhz = spaceborne_doppler(sb["v_m_per_s"], sb["theta_mrad"])

    print_table("AIRBORNE", ab["v_m_per_s"], ab["alpha_deg"], ab_mhz,
                "v (m/s)", "α (deg)")
    print_table("SPACEBORNE", sb["v_m_per_s"], sb["theta_mrad"], sb_mhz,
                "v (m/s)", "θ (mrad)")

    np.savez(
        DATA / "doppler_cases.npz",
        # airborne
        ab_v          = ab["v_m_per_s"],
        ab_alpha_deg  = ab["alpha_deg"],
        ab_alt_km     = ab["alt_km"],
        ab_delta_nu_hz   = ab_hz,
        ab_delta_nu_cm1  = ab_cm1,
        ab_delta_nu_mhz  = ab_mhz,
        # spaceborne
        sb_v             = sb["v_m_per_s"],
        sb_theta_mrad    = sb["theta_mrad"],
        sb_delta_nu_hz   = sb_hz,
        sb_delta_nu_cm1  = sb_cm1,
        sb_delta_nu_mhz  = sb_mhz,
        # constants
        w_on_cm1 = np.array(W_ON_CM1),
        nu0_hz   = np.array(NU0_HZ),
    )
    print("\nSaved doppler_cases.npz")


if __name__ == "__main__":
    main()
