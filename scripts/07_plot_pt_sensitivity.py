"""Plot pressure-temperature sensitivity of H2O cross section to Doppler shift.

Output:
  data/pt_cross_section_sensitivity.npz
  figures/pt_cross_section_sensitivity.png
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np

from h2o_lut import (
    load_h2o_lut,
    interpolate_spectrum_pt,
    interpolate_pt_grid_at_wavenumber,
)

sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"
FIGURES = ROOT / "figures"
FIGURES.mkdir(exist_ok=True)

C_CM_PER_S = 2.99792458e10
W_ON_CM1 = 12151.8102

OFFSET_MIN_MHZ = -200.0
OFFSET_MAX_MHZ = 200.0
OFFSET_STEP_MHZ = 1.0
REPRESENTATIVE_SHIFT_MHZ = 30.0

TEMP_GRID_K = np.arange(200.0, 310.0 + 1e-9, 2.0)
PRESSURE_GRID_HPA = np.linspace(200.0, 1000.0, 81)

PANEL_A_T_K = 250.0
PANEL_A_PRESSURES_HPA = [1000.0, 800.0, 600.0, 400.0, 200.0]

PANEL_B_P_HPA = 400.0
PANEL_B_TEMPS_K = [220.0, 240.0, 260.0, 280.0, 300.0]

SIGMA_MASK_THRESHOLD = 1e-25

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 10,
    "axes.linewidth": 0.8,
    "lines.linewidth": 1.4,
    "figure.dpi": 150,
})


def mhz_to_cm1(offset_mhz):
    return offset_mhz * 1e6 / C_CM_PER_S


def upper_limit(values):
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return 1.0
    lim = np.nanmax(finite)
    return float(lim) if np.isfinite(lim) and lim != 0 else 1.0


def sigma_pt(lut, wn, pre, tem, pressure_hpa, temperature_k, offset_mhz):
    return interpolate_pt_grid_at_wavenumber(
        lut, pre, tem, wn,
        np.asarray(pressure_hpa) * 100.0,
        np.asarray(temperature_k),
        W_ON_CM1 + mhz_to_cm1(offset_mhz),
    )


def main():
    for legacy_out in FIGURES.glob("fig*_pt_cross_section_sensitivity.png"):
        legacy_out.unlink()
        print(f"Removed legacy figure {legacy_out.name}")

    lut, wn, pre, tem, source = load_h2o_lut(require_py4cats=True)
    print(f"LUT source: {source}")
    print(f"LUT shape: {lut.shape}")
    print(f"Wavenumber range: {wn.min():.4f}-{wn.max():.4f} cm^-1")
    print(f"Pressure range: {pre.min():.1f}-{pre.max():.1f} Pa")
    print(f"Temperature range: {tem.min():.1f}-{tem.max():.1f} K")

    offsets_mhz = np.arange(
        OFFSET_MIN_MHZ, OFFSET_MAX_MHZ + 1e-9, OFFSET_STEP_MHZ)
    wn_targets = W_ON_CM1 + mhz_to_cm1(offsets_mhz)

    spectra_by_p = []
    for p_hpa in PANEL_A_PRESSURES_HPA:
        spectra_by_p.append(interpolate_spectrum_pt(
            lut, pre, tem, wn, p_hpa * 100.0, PANEL_A_T_K, wn_targets))

    spectra_by_t = []
    for t_k in PANEL_B_TEMPS_K:
        spectra_by_t.append(interpolate_spectrum_pt(
            lut, pre, tem, wn, PANEL_B_P_HPA * 100.0, t_k, wn_targets))

    sigma_0 = sigma_pt(lut, wn, pre, tem, PRESSURE_GRID_HPA, TEMP_GRID_K, 0.0)
    sigma_p1 = sigma_pt(lut, wn, pre, tem, PRESSURE_GRID_HPA, TEMP_GRID_K, 1.0)
    sigma_m1 = sigma_pt(lut, wn, pre, tem, PRESSURE_GRID_HPA, TEMP_GRID_K, -1.0)
    sigma_rep = sigma_pt(
        lut, wn, pre, tem, PRESSURE_GRID_HPA, TEMP_GRID_K,
        REPRESENTATIVE_SHIFT_MHZ)

    with np.errstate(divide="ignore", invalid="ignore"):
        sensitivity = ((sigma_p1 - sigma_m1) / 2.0) / sigma_0 * 100.0
        epsilon_rep = (sigma_rep - sigma_0) / sigma_0 * 100.0

    weak_mask = sigma_0 < SIGMA_MASK_THRESHOLD
    sensitivity = np.where(weak_mask, np.nan, sensitivity)
    epsilon_rep = np.where(weak_mask, np.nan, epsilon_rep)

    sensitivity_abs = np.abs(sensitivity)
    sens_vmax = upper_limit(sensitivity_abs)
    abs_delta_sigma = np.where(weak_mask, np.nan, np.abs(sigma_rep - sigma_0))
    abs_delta_sigma_scaled = abs_delta_sigma * 1e24
    abs_delta_vmax = upper_limit(abs_delta_sigma_scaled)

    data_out = DATA / "pt_cross_section_sensitivity.npz"
    np.savez(
        data_out,
        offsets_mhz=offsets_mhz,
        panel_a_temperature_K=np.array(PANEL_A_T_K),
        panel_a_pressures_hPa=np.array(PANEL_A_PRESSURES_HPA),
        panel_a_sigma=np.array(spectra_by_p),
        panel_b_pressure_hPa=np.array(PANEL_B_P_HPA),
        panel_b_temperatures_K=np.array(PANEL_B_TEMPS_K),
        panel_b_sigma=np.array(spectra_by_t),
        pressure_grid_hPa=PRESSURE_GRID_HPA,
        temperature_grid_K=TEMP_GRID_K,
        sigma_0=sigma_0,
        sensitivity_percent_per_MHz=sensitivity,
        sensitivity_abs_percent_per_MHz=sensitivity_abs,
        representative_shift_MHz=np.array(REPRESENTATIVE_SHIFT_MHZ),
        epsilon_sigma_percent=epsilon_rep,
        abs_delta_sigma=abs_delta_sigma,
        abs_delta_sigma_1e24=abs_delta_sigma_scaled,
        sigma_mask_threshold=np.array(SIGMA_MASK_THRESHOLD),
        lut_source=np.array(source),
    )
    print(f"Saved {data_out}")

    fig, axes = plt.subplots(2, 2, figsize=(11, 8.2), constrained_layout=True)
    ax_a, ax_b, ax_c, ax_d = axes.ravel()
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]

    for i, (p_hpa, xs) in enumerate(zip(PANEL_A_PRESSURES_HPA, spectra_by_p)):
        ax_a.plot(offsets_mhz, xs, color=colors[i % len(colors)],
                  label=f"{p_hpa:.0f} hPa")
    ax_a.axvline(0, color="0.3", lw=0.8, ls=":")
    ax_a.set_xlabel(r"Frequency offset $\Delta\nu$ (MHz)")
    ax_a.set_ylabel(r"$\sigma_\mathrm{on}$ (cm$^2$ molecule$^{-1}$)")
    ax_a.set_title(f"(a) Pressure slices at T = {PANEL_A_T_K:.0f} K",
                   loc="left", fontweight="bold")
    ax_a.legend(title="Pressure", fontsize=8, title_fontsize=8)
    ax_a.yaxis.set_major_formatter(mticker.ScalarFormatter(useMathText=True))
    ax_a.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))

    for i, (t_k, xs) in enumerate(zip(PANEL_B_TEMPS_K, spectra_by_t)):
        ax_b.plot(offsets_mhz, xs, color=colors[i % len(colors)],
                  label=f"{t_k:.0f} K")
    ax_b.axvline(0, color="0.3", lw=0.8, ls=":")
    ax_b.set_xlabel(r"Frequency offset $\Delta\nu$ (MHz)")
    ax_b.set_ylabel(r"$\sigma_\mathrm{on}$ (cm$^2$ molecule$^{-1}$)")
    ax_b.set_title(f"(b) Temperature slices at P = {PANEL_B_P_HPA:.0f} hPa",
                   loc="left", fontweight="bold")
    ax_b.legend(title="Temperature", fontsize=8, title_fontsize=8)
    ax_b.yaxis.set_major_formatter(mticker.ScalarFormatter(useMathText=True))
    ax_b.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))

    extent = [TEMP_GRID_K.min(), TEMP_GRID_K.max(),
              PRESSURE_GRID_HPA.max(), PRESSURE_GRID_HPA.min()]
    heatmap_cmap = "magma"

    im_c = ax_c.imshow(
        sensitivity_abs, aspect="auto", origin="upper", extent=extent,
        cmap=heatmap_cmap, vmin=0.0, vmax=sens_vmax)
    ax_c.set_xlabel("Temperature (K)")
    ax_c.set_ylabel("Pressure (hPa)")
    ax_c.set_title(r"(c) Local sensitivity $|(1/\sigma)\,d\sigma/d\nu|$",
                   loc="left", fontweight="bold")
    cbar_c = fig.colorbar(im_c, ax=ax_c, pad=0.02)
    cbar_c.set_label("% per MHz")

    im_d = ax_d.imshow(
        abs_delta_sigma_scaled, aspect="auto", origin="upper", extent=extent,
        cmap=heatmap_cmap, vmin=0.0, vmax=abs_delta_vmax)
    ax_d.set_xlabel("Temperature (K)")
    ax_d.set_ylabel("Pressure (hPa)")
    ax_d.set_title(
        rf"(d) $|\Delta\sigma|$ at $\Delta\nu$ = {REPRESENTATIVE_SHIFT_MHZ:.0f} MHz",
        loc="left", fontweight="bold")
    cbar_d = fig.colorbar(im_d, ax=ax_d, pad=0.02)
    cbar_d.set_label(r"$|\Delta\sigma|$ ($10^{-24}$ cm$^2$ molecule$^{-1}$)")

    for ax in [ax_c, ax_d]:
        ax.set_yticks([200, 400, 600, 800, 1000])
        ax.grid(False)

    out = FIGURES / "pt_cross_section_sensitivity.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)

    print(f"Saved {out}")
    print(f"Panel C color range: 0 to {sens_vmax:.3g} %/MHz")
    print(f"Panel D color range: 0 to {abs_delta_vmax:.3g} "
          "x10^-24 cm^2 molecule^-1")


if __name__ == "__main__":
    main()
