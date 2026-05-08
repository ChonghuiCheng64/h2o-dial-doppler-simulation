"""Plot retrieval-error sensitivity to the assumed Rayleigh spectral fraction.

The effective online absorption cross section is modeled as a weighted mixture
of a Rayleigh-Doppler-broadened molecular return and a narrow-spectrum
particle-dominated return:

    sigma_on,eff = f_R * sigma_on,RD + (1 - f_R) * sigma_on,narrow

The offline cross section is kept as the narrow-spectrum value, consistent
with its weak and spectrally flat absorption region in the current DIAL setup.

Outputs
-------
data/rayleigh_fraction_sensitivity.npz
figures/rayleigh_fraction_sensitivity.png
"""

from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"
FIGURES = ROOT / "figures"
FIGURES.mkdir(exist_ok=True)

F_R_VALUES = np.array([0.25, 0.50, 0.75, 1.00], dtype=float)

AIRBORNE_CASES = [
    {
        "key": "airborne_typical",
        "label": r"$v=120$ m s$^{-1}$, $\alpha=1^\circ$",
        "v": 120.0,
        "alpha_deg": 1.0,
        "alt_max_km": 12.0,
    },
    {
        "key": "airborne_high_end",
        "label": r"$v=250$ m s$^{-1}$, $\alpha=5^\circ$",
        "v": 250.0,
        "alpha_deg": 5.0,
        "alt_max_km": 12.0,
    },
]

SPACEBORNE_CASES = [
    {
        "key": "spaceborne_typical",
        "label": r"$v=7$ km s$^{-1}$, $\theta=0.1$ mrad",
        "theta_mrad": 0.1,
        "alt_max_km": 16.0,
    },
    {
        "key": "spaceborne_high_end",
        "label": r"$v=7$ km s$^{-1}$, $\theta=0.2$ mrad",
        "theta_mrad": 0.2,
        "alt_max_km": 16.0,
    },
]

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 10,
    "axes.linewidth": 0.8,
    "lines.linewidth": 1.6,
    "figure.dpi": 150,
})


def interp_xs(xs_array: np.ndarray, offsets_mhz: np.ndarray, target_mhz: float) -> np.ndarray:
    """Interpolate cross-section profiles along the Doppler-offset axis."""
    return np.array([
        np.interp(target_mhz, offsets_mhz, xs_array[iz, :])
        for iz in range(xs_array.shape[0])
    ])


def compute_error_profile(
    xs_on: np.ndarray,
    xs_off: np.ndarray,
    offsets_mhz: np.ndarray,
    xs_on0: np.ndarray,
    xs_off0: np.ndarray,
    delta_nu_mhz: float,
) -> np.ndarray:
    xs_on_d = interp_xs(xs_on, offsets_mhz, delta_nu_mhz)
    xs_off_d = interp_xs(xs_off, offsets_mhz, delta_nu_mhz)

    delta_sigma0 = xs_on0 - xs_off0
    delta_sigma_d = xs_on_d - xs_off_d
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(np.abs(delta_sigma_d) > 1e-40,
                        delta_sigma0 / delta_sigma_d - 1.0,
                        np.nan)


def nearest_index(values: np.ndarray, target: float, name: str) -> int:
    idx = int(np.argmin(np.abs(values - target)))
    if not np.isclose(values[idx], target):
        raise ValueError(f"Could not find {name}={target}; nearest is {values[idx]}")
    return idx


def mixed_online_lut(narrow, rd, f_r: float) -> tuple[np.ndarray, np.ndarray]:
    xs_on = f_r * rd["xs_on"] + (1.0 - f_r) * narrow["xs_on"]
    xs_on0 = f_r * rd["xs_on0"] + (1.0 - f_r) * narrow["xs_on0"]
    return xs_on, xs_on0


def evaluate_cases() -> dict[str, np.ndarray]:
    narrow = np.load(DATA / "h2o_cross_section_lut.npz")
    rd = np.load(DATA / "h2o_cross_section_lut_rd.npz")
    dop = np.load(DATA / "doppler_cases.npz")

    offsets_mhz = narrow["offsets_mhz"]
    alt_km = narrow["altitude_km"]
    xs_off = narrow["xs_off"]
    xs_off0 = narrow["xs_off0"]

    if not np.array_equal(offsets_mhz, rd["offsets_mhz"]):
        raise RuntimeError("Narrow and RD LUT offset grids do not match.")
    if not np.array_equal(alt_km, rd["altitude_km"]):
        raise RuntimeError("Narrow and RD LUT altitude grids do not match.")

    ab_v = dop["ab_v"]
    ab_alpha = dop["ab_alpha_deg"]
    ab_dnu = dop["ab_delta_nu_mhz"]
    sb_theta = dop["sb_theta_mrad"]
    sb_dnu = dop["sb_delta_nu_mhz"].squeeze()

    results = {
        "f_R": F_R_VALUES.copy(),
        "airborne_typical": np.zeros_like(F_R_VALUES),
        "airborne_high_end": np.zeros_like(F_R_VALUES),
        "spaceborne_typical": np.zeros_like(F_R_VALUES),
        "spaceborne_high_end": np.zeros_like(F_R_VALUES),
    }

    for i_f, f_r in enumerate(F_R_VALUES):
        xs_on_eff, xs_on0_eff = mixed_online_lut(narrow, rd, float(f_r))

        for case in AIRBORNE_CASES:
            iv = nearest_index(ab_v, case["v"], "airborne speed")
            ia = nearest_index(ab_alpha, case["alpha_deg"], "airborne angle")
            eps = compute_error_profile(
                xs_on_eff, xs_off, offsets_mhz, xs_on0_eff, xs_off0,
                float(ab_dnu[iv, ia]))
            mask = alt_km <= case["alt_max_km"]
            results[case["key"]][i_f] = np.nanmax(np.abs(eps[mask])) * 100.0

        for case in SPACEBORNE_CASES:
            it = nearest_index(sb_theta, case["theta_mrad"], "spaceborne theta")
            eps = compute_error_profile(
                xs_on_eff, xs_off, offsets_mhz, xs_on0_eff, xs_off0,
                float(sb_dnu[it]))
            mask = alt_km <= case["alt_max_km"]
            results[case["key"]][i_f] = np.nanmax(np.abs(eps[mask])) * 100.0

    return results


def plot_results(results: dict[str, np.ndarray]) -> None:
    f_r = results["f_R"]
    fig, axes = plt.subplots(1, 2, figsize=(8.2, 3.5), constrained_layout=True)

    groups = [
        (axes[0], AIRBORNE_CASES, "(a) Airborne"),
        (axes[1], SPACEBORNE_CASES, "(b) Spaceborne"),
    ]
    markers = ["o", "s"]
    colors = ["#2b6cb0", "#c2410c"]

    for ax, cases, panel_label in groups:
        for case, marker, color in zip(cases, markers, colors):
            ax.plot(
                f_r,
                results[case["key"]],
                marker=marker,
                ms=5,
                color=color,
                label=case["label"],
            )
        ax.set_xlabel(r"Rayleigh spectral fraction $f_R$")
        ax.set_ylabel(r"Maximum $|\varepsilon_N|$ (%)")
        ax.set_xlim(0.22, 1.03)
        ax.set_xticks(f_r)
        panel_max = max(float(np.nanmax(results[case["key"]])) for case in cases)
        ax.set_ylim(0.0, panel_max * 1.12)
        ax.grid(True, color="0.86", linewidth=0.7)
        ax.text(
            0.02,
            0.96,
            panel_label,
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontweight="bold",
        )
        ax.legend(frameon=False, fontsize=7.5, loc="upper right")

    out_path = FIGURES / "rayleigh_fraction_sensitivity.png"
    fig.savefig(out_path, dpi=250, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


def save_results(results: dict[str, np.ndarray]) -> None:
    out_path = DATA / "rayleigh_fraction_sensitivity.npz"
    payload = {k: np.asarray(v) for k, v in results.items()}
    np.savez(out_path, **payload)
    print(f"Saved {out_path}")

    print("\nMaximum |epsilon_N| (%)")
    header = "f_R      " + "  ".join(k for k in results if k != "f_R")
    print(header)
    for i, f_r in enumerate(results["f_R"]):
        vals = [results[k][i] for k in results if k != "f_R"]
        print(f"{f_r:4.2f}  " + "  ".join(f"{v:9.4f}" for v in vals))


def main() -> None:
    results = evaluate_cases()
    save_results(results)
    plot_results(results)


if __name__ == "__main__":
    main()
