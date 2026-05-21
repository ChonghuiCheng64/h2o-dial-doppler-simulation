"""
Plot the Py4CAtS high-resolution validation LUT in the same four-panel style
as the pressure-temperature cross-section sensitivity figure.

Input:
  data/py4cats_validation/py4cats_validation_lut.npz

Output:
  figures/pt_cross_section_sensitivity_highLUTRes.png
"""

import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
import numpy as np

sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"
FIGURES = ROOT / "figures"
FIGURES.mkdir(exist_ok=True)

C_CM_PER_S = 2.99792458e10
W_ON_CM1 = 12151.8102

PANEL_A_T_K = 250.0
PANEL_A_PRESSURES_HPA = [1000.0, 700.0, 400.0, 200.0]

PANEL_B_P_HPA = 400.0
PANEL_B_TEMPS_K = [220.0, 240.0, 260.0, 280.0, 300.0]

REPRESENTATIVE_SHIFT_MHZ = 30.0

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 10,
    "axes.linewidth": 0.8,
    "lines.linewidth": 1.4,
    "figure.dpi": 150,
})


def cm1_to_mhz_delta(wavenumber_cm1):
    return (wavenumber_cm1 - W_ON_CM1) * C_CM_PER_S / 1e6


def nearest_index(values, target):
    return int(np.argmin(np.abs(values - target)))


def upper_limit(values):
    finite = values[np.isfinite(values)]
    if finite.size == 0:
        return 1.0
    lim = np.nanmax(finite)
    if not np.isfinite(lim) or lim == 0:
        lim = 1.0
    return lim


def grid_edges(centers):
    centers = np.asarray(centers, dtype=float)
    if centers.ndim != 1 or centers.size < 2:
        raise ValueError("Need at least two grid centers.")
    mids = (centers[:-1] + centers[1:]) / 2.0
    first = centers[0] - (mids[0] - centers[0])
    last = centers[-1] + (centers[-1] - mids[-1])
    return np.concatenate([[first], mids, [last]])


def main():
    data_path = DATA / "py4cats_validation" / "py4cats_validation_lut.npz"
    if not data_path.exists():
        raise FileNotFoundError(
            f"Missing {data_path}. Run scripts/08_py4cats_validation_lut.py first."
        )

    data = np.load(data_path)
    pressure_hpa = data["pressure_grid_hPa"]
    temperature_k = data["temperature_grid_K"]
    wavenumber_cm1 = data["wavenumber_cm1"]
    xs = data["xs_py4cats"]
    sensitivity_abs = data["sensitivity_abs_percent_per_MHz_py4cats"]
    abs_delta_sigma_scaled = data["abs_delta_sigma_1e24_py4cats"]

    offsets_mhz = cm1_to_mhz_delta(wavenumber_cm1)
    sens_vmax = upper_limit(sensitivity_abs)
    abs_delta_vmax = upper_limit(abs_delta_sigma_scaled)

    fig, axes = plt.subplots(2, 2, figsize=(11, 8.2), constrained_layout=True)
    ax_a, ax_b, ax_c, ax_d = axes.ravel()
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]

    i_t = nearest_index(temperature_k, PANEL_A_T_K)
    for i, p_hpa in enumerate(PANEL_A_PRESSURES_HPA):
        i_p = nearest_index(pressure_hpa, p_hpa)
        ax_a.plot(offsets_mhz, xs[i_p, i_t, :],
                  color=colors[i % len(colors)],
                  label=f"{pressure_hpa[i_p]:.0f} hPa")
    ax_a.axvline(0, color="0.3", lw=0.8, ls=":")
    ax_a.set_xlabel(r"Frequency offset $\Delta\nu$ (MHz)")
    ax_a.set_ylabel(r"$\sigma_\mathrm{on}$ (cm$^2$ molecule$^{-1}$)")
    ax_a.set_title(
        f"(a) Pressure slices at T = {temperature_k[i_t]:.0f} K",
        loc="left", fontweight="bold")
    ax_a.legend(title="Pressure", fontsize=8, title_fontsize=8)
    ax_a.yaxis.set_major_formatter(mticker.ScalarFormatter(useMathText=True))
    ax_a.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))

    i_p = nearest_index(pressure_hpa, PANEL_B_P_HPA)
    for i, t_k in enumerate(PANEL_B_TEMPS_K):
        i_t = nearest_index(temperature_k, t_k)
        ax_b.plot(offsets_mhz, xs[i_p, i_t, :],
                  color=colors[i % len(colors)],
                  label=f"{temperature_k[i_t]:.0f} K")
    ax_b.axvline(0, color="0.3", lw=0.8, ls=":")
    ax_b.set_xlabel(r"Frequency offset $\Delta\nu$ (MHz)")
    ax_b.set_ylabel(r"$\sigma_\mathrm{on}$ (cm$^2$ molecule$^{-1}$)")
    ax_b.set_title(
        f"(b) Temperature slices at P = {pressure_hpa[i_p]:.0f} hPa",
        loc="left", fontweight="bold")
    ax_b.legend(title="Temperature", fontsize=8, title_fontsize=8)
    ax_b.yaxis.set_major_formatter(mticker.ScalarFormatter(useMathText=True))
    ax_b.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))

    temp_edges = grid_edges(temperature_k)
    pressure_edges = grid_edges(pressure_hpa)
    heatmap_cmap = "magma"

    im_c = ax_c.pcolormesh(
        temp_edges, pressure_edges, sensitivity_abs,
        cmap=heatmap_cmap, vmin=0.0, vmax=sens_vmax, shading="auto")
    ax_c.set_xlabel("Temperature (K)")
    ax_c.set_ylabel("Pressure (hPa)")
    ax_c.set_title(r"(c) Local sensitivity $|(1/\sigma)\,d\sigma/d\nu|$",
                   loc="left", fontweight="bold")
    cbar_c = fig.colorbar(im_c, ax=ax_c, pad=0.02)
    cbar_c.set_label("% per MHz")

    im_d = ax_d.pcolormesh(
        temp_edges, pressure_edges, abs_delta_sigma_scaled,
        cmap=heatmap_cmap, vmin=0.0, vmax=abs_delta_vmax, shading="auto")
    ax_d.set_xlabel("Temperature (K)")
    ax_d.set_ylabel("Pressure (hPa)")
    ax_d.set_title(
        rf"(d) $|\Delta\sigma|$ at $\Delta\nu$ = {REPRESENTATIVE_SHIFT_MHZ:.0f} MHz",
        loc="left", fontweight="bold")
    cbar_d = fig.colorbar(im_d, ax=ax_d, pad=0.02)
    cbar_d.set_label(r"$|\Delta\sigma|$ ($10^{-24}$ cm$^2$ molecule$^{-1}$)")

    for ax in [ax_c, ax_d]:
        ax.set_ylim(pressure_hpa.max(), pressure_hpa.min())
        ax.set_yticks([200, 400, 600, 800, 1000])
        ax.grid(False)

    out = FIGURES / "pt_cross_section_sensitivity_highLUTRes.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)

    print(f"Saved {out}")
    print(f"Panel C color range: 0 to {sens_vmax:.3g} %/MHz")
    print(f"Panel D color range: 0 to {abs_delta_vmax:.3g} "
          "x10^-24 cm^2 molecule^-1")
    print(f"Pressure range: {pressure_hpa.min():.0f}-{pressure_hpa.max():.0f} hPa "
          f"({pressure_hpa.size} native LUT nodes)")
    print(f"Wavenumber spacing: {np.median(np.diff(wavenumber_cm1)):.3e} cm^-1 "
          f"({np.median(np.diff(wavenumber_cm1)) * C_CM_PER_S / 1e6:.3f} MHz)")


if __name__ == "__main__":
    main()
