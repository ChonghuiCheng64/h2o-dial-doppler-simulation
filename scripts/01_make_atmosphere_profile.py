"""
Load atmos_USS.txt and produce a clean atmosphere profile at target vertical resolution.
Outputs data/atmosphere_profile.npz with arrays on a uniform altitude grid.
"""

import numpy as np
from pathlib import Path

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"

# ---- configuration --------------------------------------------------------
VERT_RESO_KM = 0.3          # target vertical resolution (km)
ALT_MAX_KM   = 40.0         # maximum altitude to keep
# ---------------------------------------------------------------------------


def load_raw(filepath):
    return np.loadtxt(filepath, comments="#")


def make_profile(vert_reso_km=VERT_RESO_KM, alt_max_km=ALT_MAX_KM):
    raw = load_raw(DATA / "atmos_USS.txt")

    alt_raw  = raw[:, 0]          # km
    pre_raw  = raw[:, 1] * 100.0  # mb → Pa
    tem_raw  = raw[:, 2]          # K
    nd_raw   = raw[:, 3]          # air number density  cm⁻³
    h2o_ppm  = raw[:, 4]          # ppm (volume mixing ratio × 1e6)

    h2o_nd_raw = nd_raw * h2o_ppm * 1e-6   # H2O number density  cm⁻³

    # uniform altitude grid
    alt = np.arange(0.0, alt_max_km + 1e-9, vert_reso_km)

    def interp(y):
        return np.interp(alt, alt_raw, y)

    pre     = interp(pre_raw)
    tem     = interp(tem_raw)
    nd_air  = interp(nd_raw)
    nd_h2o  = interp(h2o_nd_raw)

    np.savez(
        DATA / "atmosphere_profile.npz",
        altitude_km = alt,
        pressure_Pa = pre,
        temperature_K = tem,
        air_number_density_cm3 = nd_air,
        h2o_number_density_cm3 = nd_h2o,
        vert_reso_km = np.array(vert_reso_km),
    )
    print(f"Saved atmosphere_profile.npz  ({len(alt)} levels, dz={vert_reso_km} km)")
    return alt, pre, tem, nd_air, nd_h2o


def main():
    make_profile()


if __name__ == "__main__":
    main()
