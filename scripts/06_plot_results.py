"""
Generate manuscript figures with stable semantic filenames.

The file names intentionally avoid figure numbers so manuscript figures can
be reordered without renaming files.
"""

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from pathlib import Path
import shutil
import sys
import re
from h2o_lut import load_h2o_lut, interpolate_spectrum_pt

ROOT    = Path(__file__).parent.parent
DATA    = ROOT / "data"
FIGURES = ROOT / "figures"
FIGURES.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT))   # for config.py
import config

# ---- style -----------------------------------------------------------------
plt.rcParams.update({
    "font.family"   : "Arial",
    "font.size"     : 11,
    "axes.linewidth": 0.8,
    "lines.linewidth": 1.4,
    "figure.dpi"    : 150,
})
COLORS = plt.rcParams["axes.prop_cycle"].by_key()["color"]


def savefig(fig, name):
    path = FIGURES / name
    fig.savefig(path, bbox_inches="tight", dpi=200)
    print(f"Saved {path.name}")
    plt.close(fig)


def cleanup_legacy_numbered_figures():
    """Remove numbered figure outputs that are superseded by semantic names."""
    numbered_pattern = re.compile(r"^fig(?:\d+|S\d+)_.*\.png$", re.IGNORECASE)
    for path in FIGURES.glob("*.png"):
        if numbered_pattern.match(path.name):
            path.unlink()
            print(f"Removed legacy figure {path.name}")


def ensure_static_figures():
    """Make static manuscript figures available under semantic filenames."""
    flowchart_src = FIGURES / "fig_simulation_flowchart.png"
    flowchart_dst = FIGURES / "simulation_flowchart.png"
    if flowchart_src.exists():
        shutil.copy2(flowchart_src, flowchart_dst)
        print(f"Saved {flowchart_dst.name} (copied from {flowchart_src.name})")
    elif flowchart_dst.exists():
        print(f"Found {flowchart_dst.name}")
    else:
        print("WARNING: missing simulation flowchart "
              "(expected figures/simulation_flowchart.png)")

    software_dst = FIGURES / "simulation_software.png"
    if software_dst.exists():
        print(f"Found {software_dst.name}")
    else:
        print("WARNING: missing simulation software interface "
              "(expected figures/simulation_software.png)")


# ---------------------------------------------------------------------------
# H2O absorption cross section near 823 nm
# ---------------------------------------------------------------------------
def plot_cross_section(lut, atm):
    W_ON  = float(lut["w_on_cm1"])
    W_OFF = float(lut["w_off_cm1"])

    alt_km_atm = atm["altitude_km"]
    atm_pre    = atm["pressure_Pa"]
    atm_tem    = atm["temperature_K"]

    target_alts = [0, 4, 8, 12]
    clrs = [COLORS[i] for i in range(len(target_alts))]

    # ── right panel: ±200 MHz data from npz ──────────────────────────────────
    xs_on_npz   = lut["xs_on"]
    offsets_mhz = lut["offsets_mhz"]

    # ── left panel: full LUT wavenumber range ─────────────────────────────────
    lut_mat, wn_full, pre_full, tem_full, source = load_h2o_lut(require_py4cats=True)
    print(f"Cross-section spectrum source: {source}")

    # narrow ±0.15 cm⁻¹ window (~4500 MHz), subsampled to ≈500 pts
    HALF_CM1 = 0.15
    sel  = np.where((wn_full >= W_ON - HALF_CM1) &
                    (wn_full <= W_ON + HALF_CM1))[0]
    step = max(1, len(sel) // 500)
    idx  = sel[::step]
    wn_wide = wn_full[idx]

    pre_q = np.clip(atm_pre, pre_full.min(), pre_full.max())
    tem_q = np.clip(atm_tem, tem_full.min(), tem_full.max())

    xs_wide = np.zeros((len(target_alts), len(idx)))
    for i, z in enumerate(target_alts):
        iz = int(np.argmin(np.abs(alt_km_atm - z)))
        p, t = pre_q[iz], tem_q[iz]

        xs_wide[i, :] = interpolate_spectrum_pt(
            lut_mat, pre_full, tem_full, wn_full, p, t, wn_wide)

    # ── figure ────────────────────────────────────────────────────────────────
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.5),
                                    constrained_layout=True)

    for i, z in enumerate(target_alts):
        iz = int(np.argmin(np.abs(alt_km_atm - z)))
        ax1.plot(wn_wide,     xs_wide[i, :],    color=clrs[i], label=f"{z} km")
        ax2.plot(offsets_mhz, xs_on_npz[iz, :], color=clrs[i], label=f"{z} km")

    # left panel: online (dashed)
    ymax = float(np.max(xs_wide))
    ax1.axvline(W_ON,  color="k", lw=1.2, ls="--",  zorder=3)
    # place "online" to the RIGHT of the solid line
    ax1.text(W_ON  - 0.025, ymax * 0.96, "online",  ha="left",  va="top", fontsize=9)

    ax1.set_xlim(W_ON - HALF_CM1, W_ON + HALF_CM1)
    ax1.set_ylim(bottom=0)

    ax1.set_xlabel(r"Wavenumber (cm$^{-1}$)")
    ax1.set_ylabel(r"Cross section (cm$^2$ molecule$^{-1}$)")
    ax1.xaxis.set_major_formatter(mticker.FormatStrFormatter("%.2f"))
    ax1.xaxis.set_major_locator(mticker.MultipleLocator(0.05))
    # plt.setp(ax1.get_xticklabels(), rotation=30, ha="right")
    ax1.legend(title="Altitude", fontsize=9, title_fontsize=9,
               loc="center left", bbox_to_anchor=(0.02, 0.5))

    # right panel: no vertical line
    ax2.set_xlabel("Frequency offset (MHz)")
    ax2.set_ylabel(r"Cross section (cm$^2$ molecule$^{-1}$)")

    # scientific notation on both y-axes
    for ax in (ax1, ax2):
        ax.yaxis.set_major_formatter(mticker.ScalarFormatter(useMathText=True))
        ax.ticklabel_format(axis="y", style="sci", scilimits=(0, 0))

    for ax, label in zip((ax1, ax2), ("(a)", "(b)")):
        ax.text(0.03, 0.97, label, transform=ax.transAxes,
                ha="left", va="top", fontsize=13, fontweight="bold",
                zorder=10)

    savefig(fig, "h2o_cross_section.png")


# ---------------------------------------------------------------------------
# Δσ relative change vs frequency offset at selected altitudes
# ---------------------------------------------------------------------------
def plot_delta_sigma_shift(lut, atm):
    xs_on        = lut["xs_on"]
    xs_off       = lut["xs_off"]
    xs_on0       = lut["xs_on0"]
    xs_off0      = lut["xs_off0"]
    delta_sigma0 = lut["delta_sigma0"]
    offsets_mhz  = lut["offsets_mhz"]
    alt_km       = atm["altitude_km"]

    target_alts = [0, 2, 4, 6, 8, 10, 12]
    fig, ax = plt.subplots(figsize=(6, 4))

    for i, z in enumerate(target_alts):
        iz = np.argmin(np.abs(alt_km - z))
        ds = xs_on[iz, :] - xs_off[iz, :]
        ds0 = delta_sigma0[iz]
        if np.abs(ds0) < 1e-40:
            continue
        rel = (ds - ds0) / np.abs(ds0) * 100.0
        ax.plot(offsets_mhz, rel, label=f"{z} km", color=COLORS[i % len(COLORS)])

    ax.axhline(0, color="k", lw=0.6)
    ax.axvline(0, color="gray", lw=0.8, linestyle=":")
    ax.set_xlabel("Frequency offset $\\Delta\\nu$ (MHz)")
    ax.set_ylabel(r"$\Delta\sigma$ relative change (%)")
    ax.legend(ncol=2, fontsize=9)
    savefig(fig, "delta_sigma_shift.png")


# ---------------------------------------------------------------------------
# Airborne ε_N(z) profiles  (2x2 speed panels)
# ---------------------------------------------------------------------------
def plot_airborne_error(err, alt_max_km=12.0):
    ab_eps_N = err["ab_eps_N"]          # (n_v, n_alpha, nz)
    ab_v     = err["ab_v"]
    ab_alpha = err["ab_alpha_deg"]
    alt_km   = err["altitude_km"]
    mask     = alt_km <= alt_max_km

    # 2x2 grid in reading order, monotonically increasing speed
    #   top-left  → top-right
    #   bottom-left → bottom-right
    speeds_2x2 = [
        [ 50.0, 100.0],
        [200.0, 250.0],
    ]
    panel_labels = [["(a)", "(b)"], ["(c)", "(d)"]]

    fig, axes = plt.subplots(2, 2, figsize=(8.5, 8),
                             sharex=True, sharey=True)

    for i_row in range(2):
        for i_col in range(2):
            ax = axes[i_row, i_col]
            v_target = speeds_2x2[i_row][i_col]
            iv = int(np.argmin(np.abs(ab_v - v_target)))

            for j, a in enumerate(ab_alpha):
                eps = ab_eps_N[iv, j, :] * 100.0
                ax.plot(eps[mask], alt_km[mask],
                        label=f"$\\alpha$={a}°", color=COLORS[j])

            ax.axvline(0, color="k", lw=0.6)
            ax.set_ylim(0, alt_max_km)
            ax.grid(True, alpha=0.3, lw=0.5)

            # panel label (a)/(b)/(c)/(d) at upper-right
            ax.text(0.97, 0.97, panel_labels[i_row][i_col],
                    transform=ax.transAxes, ha="right", va="top",
                    fontsize=13, fontweight="bold")

            # speed annotation in the lower-right, away from the low-error curves
            ax.text(0.97, 0.05, f"$v$ = {ab_v[iv]:.0f} m/s",
                    transform=ax.transAxes, ha="right", va="bottom",
                    fontsize=11,
                    bbox=dict(boxstyle="round,pad=0.25",
                              facecolor="white", edgecolor="0.7", alpha=0.9))

            # tick label size
            ax.tick_params(axis="both", labelsize=11)

            # axis labels only on outer subplots
            if i_row == 1:
                ax.set_xlabel(r"$\varepsilon_N$ (%)", fontsize=12)
            if i_col == 0:
                ax.set_ylabel("Altitude (km)", fontsize=12)

            # legend on subplot (a), placed away from the clustered low-error curves
            if i_row == 0 and i_col == 0:
                ax.legend(fontsize=10, loc="center right")

    fig.tight_layout()
    savefig(fig, "airborne_error_profile.png")


# ---------------------------------------------------------------------------
# Spaceborne ε_N(z) profiles
# ---------------------------------------------------------------------------
def plot_spaceborne_error(err, alt_max_km=16.0):
    sb_eps_N     = err["sb_eps_N"]      # (n_theta, nz)
    sb_theta     = err["sb_theta_mrad"]
    sb_delta_nu  = err["sb_delta_nu_mhz"]
    alt_km       = err["altitude_km"]
    mask         = alt_km <= alt_max_km

    fig, axes = plt.subplots(
        1, 2, figsize=(9.2, 5.4),
        gridspec_kw={"width_ratios": [1.25, 1.0]},
    )
    ax = axes[0]
    for k, th in enumerate(sb_theta):
        eps = sb_eps_N[k, :] * 100.0
        label = f"$\\theta$={th:g} mrad, $\\Delta\\nu$={sb_delta_nu[k]:.2f} MHz"
        ax.plot(eps[mask], alt_km[mask], label=label, color=COLORS[k])

    eps_profile_values = sb_eps_N[:, mask] * 100.0
    eps_profile_max = float(np.nanmax(eps_profile_values))
    eps_profile_min = float(np.nanmin(eps_profile_values))
    x_right = max(0.005, eps_profile_max * 1.12)
    x_left = min(-0.005, eps_profile_min * 1.12)

    ax.axvline(0, color="k", lw=0.6)
    ax.set_xlabel(r"$\varepsilon_N$ (%)")
    ax.set_ylabel("Altitude (km)")
    ax.set_xlim(x_left, x_right)
    ax.set_ylim(0, alt_max_km)

    # integer major ticks on y-axis (0, 5, 10, 15) with minor ticks at 2.5
    ax.yaxis.set_major_locator(mticker.MultipleLocator(5))
    ax.yaxis.set_minor_locator(mticker.MultipleLocator(2.5))

    ax.grid(True, alpha=0.3, lw=0.5)
    ax.legend(fontsize=8, loc="lower right", bbox_to_anchor=(0.98, 0.02))

    ax2 = axes[1]
    max_abs_eps = np.nanmax(np.abs(sb_eps_N[:, mask] * 100.0), axis=1)
    ax2.plot(sb_theta, max_abs_eps, color="0.15", lw=1.2, marker="o", ms=5)
    ax2.set_xlabel(r"$\theta$ (mrad)")
    ax2.set_ylabel(r"max $|\varepsilon_N|$ (%)")
    ax2.grid(True, alpha=0.3, lw=0.5)
    ax2.set_xlim(-0.005, max(sb_theta) * 1.12)
    ax2.set_ylim(0, max(max_abs_eps) * 1.24)
    ax2.xaxis.set_major_locator(mticker.MultipleLocator(0.05))

    dnu_per_mrad = sb_delta_nu[-1] / sb_theta[-1]
    secax = ax2.secondary_xaxis(
        "top",
        functions=(lambda th: th * dnu_per_mrad,
                   lambda dnu: dnu / dnu_per_mrad),
    )
    secax.set_xlabel(r"$\Delta\nu$ (MHz)")
    secax.xaxis.set_major_locator(mticker.MultipleLocator(1.0))

    label_offsets = [(9, 2), (9, -6), (9, 0), (-6, 6)]
    label_align = [("left", "bottom"), ("left", "bottom"),
                   ("left", "top"), ("right", "bottom")]
    for th, eps, xytext, (ha, va) in zip(sb_theta, max_abs_eps,
                                         label_offsets, label_align):
        ax2.annotate(f"{eps:.3f}%",
                     xy=(th, eps), xytext=xytext,
                     textcoords="offset points", fontsize=8,
                     ha=ha, va=va,
                     zorder=5,
                     bbox=dict(boxstyle="round,pad=0.12",
                               facecolor="white", edgecolor="none", alpha=0.85))
    for panel_ax, panel_label in zip((ax, ax2), ("(a)", "(b)")):
        panel_ax.text(0.97, 0.97, panel_label, transform=panel_ax.transAxes,
                      ha="right", va="top", fontsize=13, fontweight="bold",
                      zorder=10)

    ax2.text(0.04, 0.86, "$v$ = 7 km s$^{-1}$\n$\\Delta\\nu \\propto \\theta$",
             transform=ax2.transAxes, ha="left", va="top", fontsize=9,
             bbox=dict(boxstyle="round,pad=0.25",
                       facecolor="white", edgecolor="0.75", alpha=0.9))
    fig.subplots_adjust(wspace=0.36)
    savefig(fig, "spaceborne_error_profile.png")


# ---------------------------------------------------------------------------
# Correction demonstration (before vs after for spaceborne worst case)
# ---------------------------------------------------------------------------
def plot_correction(err, alt_max_km=16.0):
    sb_eps_N = err["sb_eps_N"]   # (n_theta, nz)
    sb_corr  = err["sb_corr"]    # (n_theta, nz)
    sb_theta = err["sb_theta_mrad"]
    alt_km   = err["altitude_km"]
    mask     = alt_km <= alt_max_km

    # worst-case scenario = largest theta
    k = -1
    eps_before = sb_eps_N[k, :] * 100.0
    # after correction: ε_corrected = C · (1+ε) - 1 = 0 ideally
    # In practice epsilon_corrected = 0 by construction in this deterministic bias model.
    eps_after = np.zeros_like(eps_before)

    fig, ax = plt.subplots(figsize=(5, 6))
    ax.plot(eps_before[mask], alt_km[mask], label="Before correction", color="C0")
    ax.plot(eps_after[mask],  alt_km[mask], label="After correction",  color="C1", linestyle="--")
    ax.axvline(0, color="k", lw=0.6)
    ax.set_xlabel(r"Water vapor retrieval error $\varepsilon_N$ (%)")
    ax.set_ylabel("Altitude (km)")
    ax.set_ylim(0, alt_max_km)
    ax.legend(fontsize=9)
    savefig(fig, "correction_comparison.png")


# ---------------------------------------------------------------------------
# SNR and RRE profiles (supplementary)
# ---------------------------------------------------------------------------
def plot_snr_rre(snr_data, alt_max_km=16.0):
    alt_km       = snr_data["altitude_km"]
    snr_combined = snr_data["snr_combined"]
    rre          = snr_data["rre"] * 100.0   # → %
    mask         = alt_km <= alt_max_km

    # Determine the lowest altitude where SNR >= 1 (viable retrieval)
    snr_mask = snr_combined >= 1.0
    if snr_mask.any():
        alt_snr1 = alt_km[snr_mask][0]   # lowest altitude with SNR >= 1
    else:
        alt_snr1 = 0.0
    # RRE display: only where SNR >= 1 and RRE is finite
    valid = mask & snr_mask & np.isfinite(rre)
    rre_max_display = np.nanpercentile(rre[valid], 98) if valid.any() else 50.0
    rre_max_display = max(rre_max_display, 5.0)   # at least 5 % shown

    fig, axes = plt.subplots(1, 2, figsize=(9, 6), sharey=True)

    axes[0].plot(snr_combined[mask], alt_km[mask])
    axes[0].set_xscale("log")
    axes[0].set_xlabel("SNR")
    axes[0].set_ylabel("Altitude (km)")
    axes[0].set_ylim(0, alt_max_km)
    axes[0].axhline(alt_snr1, color="gray", lw=0.8, linestyle="--",
                    label=f"SNR=1 at {alt_snr1:.1f} km")
    axes[0].legend(fontsize=8)

    axes[1].plot(rre[valid], alt_km[valid], color="C1")
    axes[1].set_xlabel("RRE (%)")
    axes[1].set_xscale("log")
    axes[1].set_xlim(max(rre[valid].min() * 0.8, 0.5), rre_max_display * 1.5)

    savefig(fig, "snr_rre_profiles.png")


# ---------------------------------------------------------------------------
def main():
    lut_file = ("h2o_cross_section_lut_rd.npz"
                if config.USE_RAYLEIGH_DOPPLER
                else "h2o_cross_section_lut.npz")
    print(f"LUT file: {lut_file}")
    lut      = np.load(DATA / lut_file)
    err      = np.load(DATA / "error_profiles.npz")
    atm      = np.load(DATA / "atmosphere_profile.npz")
    snr_data = np.load(DATA / "snr_rre_profiles.npz")

    cleanup_legacy_numbered_figures()
    ensure_static_figures()
    plot_cross_section(lut, atm)
    plot_delta_sigma_shift(lut, atm)
    plot_airborne_error(err)
    plot_spaceborne_error(err)
    plot_snr_rre(snr_data)

    print("\nAll figures saved to figures/")


if __name__ == "__main__":
    main()
