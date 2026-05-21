"""
Build a narrow high-resolution H2O cross-section validation LUT with Py4CAtS.

This script does not replace the production LUT. It downloads a small HITRAN
line list around the online H2O line, converts it with Py4CAtS higstract, runs
Py4CAtS lbl2xs on the original LUT pressure nodes, and compares the resulting
cross sections with the existing MATLAB-derived LUT.

Outputs
-------
data/py4cats_validation/py4cats_validation_lut.npz
figures/py4cats_validation_comparison.png
"""

import os
import http.client
import subprocess
import sys
import urllib.request
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy.io as sio
from scipy.interpolate import RegularGridInterpolator

sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"
FIGURES = ROOT / "figures"
WORK = DATA / "py4cats_validation"
WORK.mkdir(parents=True, exist_ok=True)
FIGURES.mkdir(exist_ok=True)

C_CM_PER_S = 2.99792458e10
W_ON_CM1 = 12151.8102

OFFSET_MAX_MHZ = 200.0
REPRESENTATIVE_SHIFT_MHZ = 30.0

TEMP_GRID_K = np.arange(200.0, 310.0 + 1e-9, 2.0)
PRESSURE_MIN_HPA = 200.0
PRESSURE_MAX_HPA = 1000.0

HITRAN_MARGIN_CM1 = 0.15
PY4CATS_SAMPLING_RATE = 2000.0
TARGET_OFFSETS_MHZ = np.array([-1.0, 0.0, 1.0, REPRESENTATIVE_SHIFT_MHZ])


def mhz_to_cm1(offset_mhz):
    return offset_mhz * 1e6 / C_CM_PER_S


def py4cats_available():
    try:
        import py4cats  # noqa: F401
        return True
    except Exception:
        return False


def write_numpy2_sitecustomize():
    """Patch Py4CAtS 4.0.0 for NumPy 2.x subprocesses."""
    patch = WORK / "sitecustomize.py"
    patch.write_text(
        "import numpy as _np\n"
        "if not hasattr(_np, 'product'):\n"
        "    _np.product = _np.prod\n",
        encoding="ascii",
    )
    return patch


def run_module(module, args):
    env = os.environ.copy()
    env["PYTHONPATH"] = (
        str(WORK) if not env.get("PYTHONPATH")
        else str(WORK) + os.pathsep + env["PYTHONPATH"]
    )
    cmd = [sys.executable, "-m", module, *map(str, args)]
    print("Running:", " ".join(cmd))
    subprocess.run(cmd, cwd=ROOT, env=env, check=True)


def download_hitran_lines(hitran_file, wn_min, wn_max):
    if hitran_file.exists() and hitran_file.stat().st_size > 0:
        print(f"Using existing HITRAN subset: {hitran_file}")
        return

    url = (
        "https://hitran.org/lbl/api?"
        f"iso_ids_list=1&numin={wn_min:.6f}&numax={wn_max:.6f}"
    )
    print(f"Downloading HITRAN subset: {url}")
    try:
        with urllib.request.urlopen(url, timeout=120) as response:
            raw = response.read()
    except http.client.IncompleteRead as err:
        raw = err.partial
        print("WARNING: HITRAN response ended early; using partial response.")
    text = raw.decode("utf-8", errors="replace")
    if not text.strip() or "Error" in text[:200]:
        raise RuntimeError("HITRAN API returned an empty/error response.")
    hitran_file.write_text(text, encoding="ascii")
    print(f"Saved {hitran_file} ({hitran_file.stat().st_size} bytes)")


def load_lut_axes():
    mat = sio.loadmat(DATA / "c03Lookuptable_H2O_Half.mat",
                      variable_names=["Pre", "Tem", "Wavenumber"])
    pre_pa = mat["Pre"].squeeze().astype(float)
    if pre_pa.max() < 1100:
        pre_pa *= 100.0
    pressure_hpa = pre_pa / 100.0
    temperature_k = mat["Tem"].squeeze().astype(float)
    wn = mat["Wavenumber"].squeeze().astype(float)
    return pressure_hpa, temperature_k, wn


def validation_pressure_grid(pressure_axis_hpa):
    mask = ((pressure_axis_hpa >= PRESSURE_MIN_HPA) &
            (pressure_axis_hpa <= PRESSURE_MAX_HPA))
    return pressure_axis_hpa[mask]


def write_pt_file(pressure_hpa, temperature_k):
    pt_file = WORK / "pt_grid_200_1000hpa_200_310k.txt"
    rows = []
    for p_hpa in pressure_hpa:
        for t_k in temperature_k:
            rows.append(f"{p_hpa:.8g} {t_k:.8g}")
    pt_file.write_text("\n".join(rows) + "\n", encoding="ascii")
    print(f"Saved {pt_file} ({len(rows)} P/T pairs)")
    return pt_file


def parse_py4cats_ascii(xs_file, n_pairs):
    arr = np.loadtxt(xs_file, comments="#")
    if arr.ndim != 2 or arr.shape[1] != n_pairs + 1:
        raise RuntimeError(
            f"Unexpected Py4CAtS table shape {arr.shape}; expected "
            f"(n_wavenumber, {n_pairs + 1})."
        )
    return arr[:, 0], arr[:, 1:]


def interp_columns(x, y_columns, x_targets):
    out = np.empty((y_columns.shape[1], len(x_targets)), dtype=float)
    for i in range(y_columns.shape[1]):
        out[i, :] = np.interp(x_targets, x, y_columns[:, i])
    return out


def existing_lut_at_targets(pressure_hpa, temperature_k, wn_targets):
    mat = sio.loadmat(DATA / "c03Lookuptable_H2O_Half.mat")
    lut = mat["Lookuptable_H2O_Half"]
    wn = mat["Wavenumber"].squeeze().astype(float)
    pre_pa = mat["Pre"].squeeze().astype(float)
    tem = mat["Tem"].squeeze().astype(float)
    if pre_pa.max() < 1100:
        pre_pa *= 100.0

    interp = RegularGridInterpolator(
        (pre_pa, tem, wn), lut, method="linear",
        bounds_error=False, fill_value=None)

    pts = []
    for p_hpa in pressure_hpa:
        for t_k in temperature_k:
            for wn_target in wn_targets:
                pts.append((p_hpa * 100.0, t_k, wn_target))
    vals = interp(np.array(pts, dtype=float))
    return vals.reshape(len(pressure_hpa), len(temperature_k), len(wn_targets))


def compute_fields(sigma_targets):
    sigma_m1 = sigma_targets[:, :, 0]
    sigma_0 = sigma_targets[:, :, 1]
    sigma_p1 = sigma_targets[:, :, 2]
    sigma_rep = sigma_targets[:, :, 3]
    with np.errstate(divide="ignore", invalid="ignore"):
        sensitivity = np.abs(((sigma_p1 - sigma_m1) / 2.0) / sigma_0 * 100.0)
    abs_delta = np.abs(sigma_rep - sigma_0) * 1e24
    return sensitivity, abs_delta


def plot_comparison(pressure_hpa, temperature_k, wn_py4cats,
                    xs_py4cats, sigma_targets_py4cats, sigma_targets_existing,
                    sensitivity_py4cats, sensitivity_existing,
                    abs_delta_py4cats, abs_delta_existing):
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.2), constrained_layout=True)
    ax_a, ax_b, ax_c, ax_d = axes.ravel()

    p_idx = int(np.argmin(np.abs(pressure_hpa - 400.0)))
    t_idx = int(np.argmin(np.abs(temperature_k - 250.0)))
    ax_a.plot((wn_py4cats - W_ON_CM1) * C_CM_PER_S / 1e6,
              xs_py4cats[p_idx, t_idx, :],
              lw=1.2, label="Py4CAtS high-res")
    ax_a.scatter(TARGET_OFFSETS_MHZ, sigma_targets_existing[p_idx, t_idx, :],
                 s=18, color="tab:red", label="Existing LUT interp.")
    ax_a.axvline(0, color="0.3", lw=0.8, ls=":")
    ax_a.set_xlabel(r"Frequency offset $\Delta\nu$ (MHz)")
    ax_a.set_ylabel(r"$\sigma_\mathrm{on}$ (cm$^2$ molecule$^{-1}$)")
    ax_a.set_title(
        f"(a) Spectrum slice, P = {pressure_hpa[p_idx]:.0f} hPa, "
        f"T = {temperature_k[t_idx]:.0f} K",
        loc="left", fontweight="bold")
    ax_a.legend(fontsize=8)

    extent = [temperature_k.min(), temperature_k.max(),
              pressure_hpa.max(), pressure_hpa.min()]
    cmap = "magma"

    im_b = ax_b.imshow(sensitivity_py4cats, aspect="auto", origin="upper",
                       extent=extent, cmap=cmap, vmin=0.0,
                       vmax=np.nanmax(sensitivity_py4cats))
    ax_b.set_title(r"(b) Py4CAtS $|(1/\sigma)d\sigma/d\nu|$",
                   loc="left", fontweight="bold")
    fig.colorbar(im_b, ax=ax_b, pad=0.02).set_label("% per MHz")

    im_c = ax_c.imshow(sensitivity_existing, aspect="auto", origin="upper",
                       extent=extent, cmap=cmap, vmin=0.0,
                       vmax=np.nanmax(sensitivity_existing))
    ax_c.set_title(r"(c) Existing LUT $|(1/\sigma)d\sigma/d\nu|$",
                   loc="left", fontweight="bold")
    fig.colorbar(im_c, ax=ax_c, pad=0.02).set_label("% per MHz")

    delta_abs_delta = abs_delta_py4cats - abs_delta_existing
    vmax = np.nanmax(np.abs(delta_abs_delta))
    im_d = ax_d.imshow(delta_abs_delta, aspect="auto", origin="upper",
                       extent=extent, cmap="coolwarm",
                       vmin=-vmax, vmax=vmax)
    ax_d.set_title(r"(d) Py4CAtS - existing $|\Delta\sigma|$",
                   loc="left", fontweight="bold")
    fig.colorbar(im_d, ax=ax_d, pad=0.02).set_label(
        r"$10^{-24}$ cm$^2$ molecule$^{-1}$")

    for ax in [ax_b, ax_c, ax_d]:
        ax.set_xlabel("Temperature (K)")
        ax.set_ylabel("Pressure (hPa)")
        ax.set_yticks([200, 400, 600, 800, 1000])

    out = FIGURES / "py4cats_validation_comparison.png"
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out}")


def main():
    if not py4cats_available():
        raise SystemExit(
            "Py4CAtS is not installed. Install the DLR wheel, for example:\n"
            "python -m pip install --no-deps "
            "https://www.atmos.eoc.dlr.de/tools/Py4CAtS/"
            "py4cats-4.0.0-py3-none-any.whl"
        )

    write_numpy2_sitecustomize()

    existing_pressure_hpa, _, _ = load_lut_axes()
    pressure_hpa = validation_pressure_grid(existing_pressure_hpa)
    temperature_k = TEMP_GRID_K

    output_wn_min = W_ON_CM1 - mhz_to_cm1(OFFSET_MAX_MHZ)
    output_wn_max = W_ON_CM1 + mhz_to_cm1(OFFSET_MAX_MHZ)
    hitran_wn_min = output_wn_min - HITRAN_MARGIN_CM1
    hitran_wn_max = output_wn_max + HITRAN_MARGIN_CM1

    hitran_file = WORK / (
        f"hitran_h2o_{hitran_wn_min:.4f}_{hitran_wn_max:.4f}.par"
        .replace(".", "p")
    )
    line_file = WORK / "h2o_validation_lines.vSEan"
    xs_pattern = str(WORK / "*_py4cats_validation_xs.txt")
    xs_file = WORK / "H2O_py4cats_validation_xs.txt"

    download_hitran_lines(hitran_file, hitran_wn_min, hitran_wn_max)
    run_module("py4cats.lbl.higstract", [
        "-m", "H2O",
        "-f", "vSEan",
        "-o", line_file,
        "-x", f"{hitran_wn_min:.6f},{hitran_wn_max:.6f}",
        hitran_file,
    ])

    pt_file = write_pt_file(pressure_hpa, temperature_k)
    run_module("py4cats.lbl.lbl2xs", [
        "-f", "a",
        "-o", xs_pattern,
        "--pT", pt_file,
        "-x", f"{output_wn_min:.8f},{output_wn_max:.8f}",
        "-s", f"{PY4CATS_SAMPLING_RATE:.0f}",
        line_file,
    ])
    if not xs_file.exists():
        raise RuntimeError(f"Expected Py4CAtS output not found: {xs_file}")

    n_pairs = len(pressure_hpa) * len(temperature_k)
    wn_py4cats, xs_table = parse_py4cats_ascii(xs_file, n_pairs)
    xs_py4cats = xs_table.T.reshape(
        len(pressure_hpa), len(temperature_k), len(wn_py4cats))

    wn_targets = W_ON_CM1 + mhz_to_cm1(TARGET_OFFSETS_MHZ)
    sigma_targets_py4cats = interp_columns(
        wn_py4cats, xs_table, wn_targets).reshape(
            len(pressure_hpa), len(temperature_k), len(wn_targets))
    sigma_targets_existing = existing_lut_at_targets(
        pressure_hpa, temperature_k, wn_targets)

    sensitivity_py4cats, abs_delta_py4cats = compute_fields(
        sigma_targets_py4cats)
    sensitivity_existing, abs_delta_existing = compute_fields(
        sigma_targets_existing)

    out_npz = WORK / "py4cats_validation_lut.npz"
    np.savez(
        out_npz,
        pressure_grid_hPa=pressure_hpa,
        temperature_grid_K=temperature_k,
        wavenumber_cm1=wn_py4cats,
        xs_py4cats=xs_py4cats,
        target_offsets_MHz=TARGET_OFFSETS_MHZ,
        sigma_targets_py4cats=sigma_targets_py4cats,
        sigma_targets_existing=sigma_targets_existing,
        sensitivity_abs_percent_per_MHz_py4cats=sensitivity_py4cats,
        sensitivity_abs_percent_per_MHz_existing=sensitivity_existing,
        abs_delta_sigma_1e24_py4cats=abs_delta_py4cats,
        abs_delta_sigma_1e24_existing=abs_delta_existing,
    )
    print(f"Saved {out_npz}")

    plot_comparison(
        pressure_hpa, temperature_k, wn_py4cats, xs_py4cats,
        sigma_targets_py4cats, sigma_targets_existing,
        sensitivity_py4cats, sensitivity_existing,
        abs_delta_py4cats, abs_delta_existing)

    def summarize(name, new, old):
        diff = new - old
        print(
            f"{name}: new range {np.nanmin(new):.4g} to {np.nanmax(new):.4g}; "
            f"old range {np.nanmin(old):.4g} to {np.nanmax(old):.4g}; "
            f"diff median {np.nanmedian(diff):.4g}, "
            f"diff maxabs {np.nanmax(np.abs(diff)):.4g}"
        )

    summarize("Sensitivity (%/MHz)", sensitivity_py4cats, sensitivity_existing)
    summarize("|Delta sigma| (1e-24)", abs_delta_py4cats, abs_delta_existing)
    print(f"Py4CAtS wavenumber grid: {len(wn_py4cats)} points, "
          f"median spacing {np.median(np.diff(wn_py4cats)):.3e} cm^-1 "
          f"({np.median(np.diff(wn_py4cats)) * C_CM_PER_S / 1e6:.3f} MHz)")


if __name__ == "__main__":
    main()
