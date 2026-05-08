"""
SNR and Relative Retrieval Error (RRE) profiles for the nominal (zero-offset)
spaceborne H2O DIAL system.  Translated from prototype MATLAB code.

Backscatter model: standard-atmosphere exponential decay (molecular + aerosol),
no CALIOP data.

Outputs data/snr_rre_profiles.npz
"""

import sys, numpy as np
from pathlib import Path
sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"
sys.path.insert(0, str(ROOT))   # for config.py
import config

# ---- system parameters (from prototype code) ------------------------------
ALT_SAT_M      = 450e3     # satellite altitude  m
V_SAT_KM_S     = 7.64      # satellite speed  km/s
LASER_ENERGY_J = 50e-3     # pulse energy  J
PULSE_WIDTH_S  = 30e-9     # pulse width  s
EMIT_FREQ_HZ   = 20.0      # laser PRF  Hz

TELESCOPE_DIA_M  = 0.6
OPT_EFFICIENCY   = 0.8
DETECTOR_GAIN    = 1.2e7
QUANTUM_EFF      = 80e-3   # A/W
FOV_RAD          = 0.12e-3
BANDWIDTH_HZ     = 4e6
DARK_CURRENT_A   = 0.2e-9
PMT_TEMP_K       = 300.0
FEEDBACK_R_OHM   = 50.0
EXCESS_NOISE     = 1.2
FILTER_BW_NM     = 0.02
SAMPLE_RATE_HZ   = 50e6

SOLAR_BG         = 0.46e-6   # W m⁻² nm⁻¹ sr⁻¹

# ---- integration settings --------------------------------------------------
HORIZ_RESO_KM  = 100.0      # target horizontal resolution  km
VERT_RESO_KM   = 0.3        # target vertical resolution  km  (matches atmosphere profile)

C_M_PER_S = 2.99792458e8
KB        = 1.38e-23
Q_C       = 1.6e-19


def backscatter_model(alt_km, wl_nm):
    """
    Simple exponential molecular + aerosol backscatter.
    Returns beta_mol, beta_aero  in km⁻¹  (matching MATLAB convention).
    """
    beta_mol  = 1.54e-3 * np.exp(-alt_km / 7.0) * (532.0 / wl_nm) ** 4
    beta_aero = ((2.47e-3 * np.exp(-alt_km / 2.0) +
                  5.13e-6 * np.exp(-((alt_km - 20.0) ** 2) / 36.0)) *
                 (532.0 / wl_nm))
    return beta_mol, beta_aero


def compute_aod_profile(alpha_profile, delta_alt_cm):
    """
    Cumulative AOD from each layer to satellite (downward integration).
    alpha_profile : (nz,)  cm⁻¹
    delta_alt_cm  : (nz,)  cm
    Returns aod   : (nz,)
    """
    nz = len(alpha_profile)
    aod = np.zeros(nz)
    for j in range(nz):
        aod[j] = np.sum(alpha_profile[j:] * delta_alt_cm[j:])
    return aod


def main():
    lut_file = ("h2o_cross_section_lut_rd.npz"
                if config.USE_RAYLEIGH_DOPPLER
                else "h2o_cross_section_lut.npz")
    print(f"LUT file: {lut_file}")
    lut = np.load(DATA / lut_file)
    atm = np.load(DATA / "atmosphere_profile.npz")

    alt_km  = atm["altitude_km"]
    nd_h2o  = atm["h2o_number_density_cm3"]

    xs_on0  = lut["xs_on0"]     # (nz,)
    xs_off0 = lut["xs_off0"]
    delta_sigma0 = lut["delta_sigma0"]

    wl_on_nm  = 1e7 / lut["w_on_cm1"]
    wl_off_nm = 1e7 / lut["w_off_cm1"]

    nz = len(alt_km)

    # derived
    LASER_POWER_W = LASER_ENERGY_J / PULSE_WIDTH_S
    TELESCOPE_AREA_M2 = np.pi * (TELESCOPE_DIA_M / 2) ** 2

    horiz_reso_ori_km = V_SAT_KM_S / EMIT_FREQ_HZ
    vert_reso_ori_km  = C_M_PER_S / SAMPLE_RATE_HZ / 1000.0

    N_SHOT = int(round(HORIZ_RESO_KM / horiz_reso_ori_km))
    K_VERT = int(round(VERT_RESO_KM  / vert_reso_ori_km))

    print(f"N_shot={N_SHOT}  k_vert={K_VERT}")

    # absorption coefficient profiles  cm⁻¹
    alpha_on  = nd_h2o * xs_on0
    alpha_off = nd_h2o * xs_off0

    # backscatter (molecular only, consistent with MATLAB "Beta_total_on = Beta_molePro_on")
    beta_on,  _ = backscatter_model(alt_km, wl_on_nm)
    beta_off, _ = backscatter_model(alt_km, wl_off_nm)
    # km⁻¹ → m⁻¹
    beta_on_m  = beta_on  * 1e-3
    beta_off_m = beta_off * 1e-3

    # layer thickness
    delta_alt_km = np.full(nz, VERT_RESO_KM)
    delta_alt_cm = delta_alt_km * 1e5

    # two-way AOD from altitude j to satellite
    aod_on  = compute_aod_profile(alpha_on,  delta_alt_cm)
    aod_off = compute_aod_profile(alpha_off, delta_alt_cm)

    # DAOD per layer
    daod = delta_alt_cm * (alpha_on - alpha_off)

    # received power  W
    dist_to_sat_m = (ALT_SAT_M - alt_km * 1e3)

    P_on  = (LASER_POWER_W * C_M_PER_S * PULSE_WIDTH_S *
             TELESCOPE_AREA_M2 * OPT_EFFICIENCY * beta_on_m *
             np.exp(-2.0 * aod_on) / (2.0 * dist_to_sat_m ** 2))
    P_off = (LASER_POWER_W * C_M_PER_S * PULSE_WIDTH_S *
             TELESCOPE_AREA_M2 * OPT_EFFICIENCY * beta_off_m *
             np.exp(-2.0 * aod_off) / (2.0 * dist_to_sat_m ** 2))

    # background power
    P_back = SOLAR_BG * TELESCOPE_AREA_M2 * FILTER_BW_NM * (np.pi * FOV_RAD ** 2 / 4.0) * OPT_EFFICIENCY

    # photocurrents  A
    I_on  = P_on  * DETECTOR_GAIN * QUANTUM_EFF
    I_off = P_off * DETECTOR_GAIN * QUANTUM_EFF

    # noise variances  A²
    noise_dark = BANDWIDTH_HZ * DARK_CURRENT_A ** 2
    noise_tem  = 4.0 * BANDWIDTH_HZ * KB * PMT_TEMP_K / FEEDBACK_R_OHM

    def shot_noise(P_sig):
        return 2.0 * Q_C * BANDWIDTH_HZ * EXCESS_NOISE * DETECTOR_GAIN ** 2 * QUANTUM_EFF * (P_back + P_sig)

    sn_on  = shot_noise(P_on)
    sn_off = shot_noise(P_off)
    noise_base = noise_dark + noise_tem

    # single-shot SNR  (layers j and j+1 both needed for derivative)
    snr_on1  = I_on[:-1]  / np.sqrt(noise_base + sn_on[:-1])  * np.sqrt(N_SHOT * K_VERT ** 3)
    snr_on2  = I_on[1:]   / np.sqrt(noise_base + sn_on[1:])   * np.sqrt(N_SHOT * K_VERT ** 3)
    snr_off1 = I_off[:-1] / np.sqrt(noise_base + sn_off[:-1]) * np.sqrt(N_SHOT * K_VERT ** 3)
    snr_off2 = I_off[1:]  / np.sqrt(noise_base + sn_off[1:])  * np.sqrt(N_SHOT * K_VERT ** 3)

    snr_combined = 1.0 / np.sqrt(
        1.0 / snr_on1 ** 2 + 1.0 / snr_on2 ** 2 +
        1.0 / snr_off1 ** 2 + 1.0 / snr_off2 ** 2)

    # RRE  (reference: Liang et al. ground-based DIAL simulation paper)
    sigma_lnR = np.sqrt(1.0/snr_on1**2 + 1.0/snr_on2**2 + 1.0/snr_off1**2 + 1.0/snr_off2**2)
    rre = sigma_lnR / (2.0 * np.abs(daod[:-1]))  # dimensionless

    # extend last element
    snr_combined = np.append(snr_combined, snr_combined[-1])
    rre          = np.append(rre, rre[-1])

    print(f"\nSNR at surface  : {snr_combined[0]:.2f}")
    iz10 = np.argmin(np.abs(alt_km - 10.0))
    print(f"SNR at 10 km    : {snr_combined[iz10]:.2f}")
    print(f"RRE at surface  : {rre[0]*100:.3f} %")
    print(f"RRE at 10 km    : {rre[iz10]*100:.3f} %")

    np.savez(
        DATA / "snr_rre_profiles.npz",
        altitude_km   = alt_km,
        P_on_W        = P_on,
        P_off_W       = P_off,
        daod          = daod,
        snr_combined  = snr_combined,
        rre           = rre,
        snr_on1       = np.append(snr_on1, snr_on1[-1]),
        snr_on2       = np.append(snr_on2, snr_on2[-1]),
        snr_off1      = np.append(snr_off1, snr_off1[-1]),
        snr_off2      = np.append(snr_off2, snr_off2[-1]),
        n_shot        = np.array(N_SHOT),
        k_vert        = np.array(K_VERT),
    )
    print("Saved snr_rre_profiles.npz")


if __name__ == "__main__":
    main()
