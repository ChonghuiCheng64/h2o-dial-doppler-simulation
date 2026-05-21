"""Plot H2O absorption cross sections from 700 to 1000 nm.

This figure provides a broad spectral context for the selected DIAL online and
offline wavelengths. A lower-resolution Py4CAtS calculation is used for the
700-1000 nm overview, and a higher-resolution calculation is used for the
inset around the current online/offline wavelengths.

Outputs
-------
data/py4cats_wide_spectrum/h2o_wide_spectrum_700_1000nm.npz
figures/h2o_wide_absorption_700_1000nm.png
"""

from pathlib import Path
import http.client
import os
import subprocess
import sys
import urllib.request

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"
FIGURES = ROOT / "figures"
WORK = DATA / "py4cats_wide_spectrum"
WORK.mkdir(parents=True, exist_ok=True)
FIGURES.mkdir(exist_ok=True)

P_HPA = 1013.25
T_K = 300.0

W_ON_CM1 = 12151.8102
W_OFF_CM1 = 12153.976

LAMBDA_MIN_NM = 700.0
LAMBDA_MAX_NM = 1000.0
INSET_HALF_WIDTH_NM = 0.35

WIDE_SAMPLING_RATE = 40
INSET_SAMPLING_RATE = 2000
HITRAN_MARGIN_CM1 = 25.0


def nm_to_cm1(wavelength_nm):
    return 1.0e7 / np.asarray(wavelength_nm, dtype=float)


def cm1_to_nm(wavenumber_cm1):
    return 1.0e7 / np.asarray(wavenumber_cm1, dtype=float)


def safe_float(value):
    return f"{value:.4f}".replace(".", "p").replace("-", "m")


def write_numpy2_sitecustomize():
    patch = WORK / "sitecustomize.py"
    patch.write_text(
        "import numpy as _np\n"
        "if not hasattr(_np, 'product'):\n"
        "    _np.product = _np.prod\n",
        encoding="ascii",
    )


def run_module(module, args, log_path=None):
    env = os.environ.copy()
    env["PYTHONPATH"] = (
        str(WORK) if not env.get("PYTHONPATH")
        else str(WORK) + os.pathsep + env["PYTHONPATH"]
    )
    cmd = [sys.executable, "-m", module, *map(str, args)]
    print("Running:", " ".join(cmd), flush=True)
    if log_path is None:
        subprocess.run(cmd, cwd=ROOT, env=env, check=True)
        return
    with open(log_path, "w", encoding="utf-8", errors="replace") as log:
        proc = subprocess.run(
            cmd, cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT)
    if proc.returncode != 0:
        text = Path(log_path).read_text(encoding="utf-8", errors="replace")
        print("\n".join(text.splitlines()[-60:]))
        raise subprocess.CalledProcessError(proc.returncode, cmd)


def download_hitran_lines(hitran_file, wn_min, wn_max):
    if hitran_file.exists() and hitran_file.stat().st_size > 0:
        print(f"Using existing HITRAN subset: {hitran_file.name}")
        return
    url = (
        "https://hitran.org/lbl/api?"
        f"iso_ids_list=1&numin={wn_min:.6f}&numax={wn_max:.6f}"
    )
    print(f"Downloading HITRAN subset: {url}")
    try:
        with urllib.request.urlopen(url, timeout=240) as response:
            raw = response.read()
    except http.client.IncompleteRead as err:
        raw = err.partial
        print("WARNING: HITRAN response ended early; using partial response.")
    text = raw.decode("utf-8", errors="replace")
    if not text.strip() or "Error" in text[:200]:
        raise RuntimeError("HITRAN API returned an empty/error response.")
    hitran_file.write_text(text, encoding="ascii")
    print(f"Saved {hitran_file.name} ({hitran_file.stat().st_size} bytes)")


def prepare_line_file(wn_min, wn_max):
    hitran_file = WORK / (
        f"hitran_h2o_{safe_float(wn_min)}_{safe_float(wn_max)}.par"
    )
    line_file = WORK / f"h2o_{safe_float(wn_min)}_{safe_float(wn_max)}.vSEan"
    download_hitran_lines(hitran_file, wn_min, wn_max)
    if line_file.exists() and line_file.stat().st_size > 0:
        print(f"Using existing Py4CAtS line file: {line_file.name}")
        return line_file
    run_module("py4cats.lbl.higstract", [
        "-m", "H2O",
        "-f", "vSEan",
        "-o", line_file,
        "-x", f"{wn_min:.6f},{wn_max:.6f}",
        hitran_file,
    ])
    return line_file


def write_pt_file():
    pt_file = WORK / "pt_1013p25hpa_300k.txt"
    # Py4CAtS 4.0 treats a single-row pT file as scalar pressure/temperature
    # in one code path. A second nearly identical row keeps the parser vectorized;
    # only the first output column is used below.
    pt_file.write_text(
        f"{P_HPA:.8g} {T_K:.8g}\n"
        f"{P_HPA:.8g} {T_K + 1e-3:.8g}\n",
        encoding="ascii",
    )
    return pt_file


def expected_xs_file(tag):
    return WORK / f"H2O_xs_{tag}.txt"


def xs_pattern(tag):
    return str(WORK / f"*_xs_{tag}.txt")


def parse_py4cats_ascii(xs_file):
    arr = np.loadtxt(xs_file, comments="#")
    if arr.ndim != 2 or arr.shape[1] < 2:
        raise RuntimeError(f"Unexpected Py4CAtS output shape: {arr.shape}")
    wn = arr[:, 0].astype(float)
    xs = arr[:, 1].astype(float)
    wl = cm1_to_nm(wn)
    order = np.argsort(wl)
    return wl[order], xs[order]


def run_xs_calc(tag, wn_min, wn_max, sampling_rate, line_file):
    out_file = expected_xs_file(tag)
    npz_file = WORK / f"h2o_{tag}.npz"
    if npz_file.exists():
        data = np.load(npz_file)
        print(f"Using cached spectrum: {npz_file.name}")
        return data["wavelength_nm"], data["cross_section_cm2"]

    for old in WORK.glob(f"*_xs_{tag}.txt"):
        old.unlink()
    pt_file = write_pt_file()
    log_path = WORK / f"py4cats_{tag}.log"
    run_module("py4cats.lbl.lbl2xs", [
        "-f", "a",
        "-o", xs_pattern(tag),
        "--pT", pt_file,
        "-x", f"{wn_min:.8f},{wn_max:.8f}",
        "-s", f"{sampling_rate:.0f}",
        "-w", f"{HITRAN_MARGIN_CM1:.3f}",
        line_file,
    ], log_path=log_path)

    if not out_file.exists():
        matches = list(WORK.glob(f"*_xs_{tag}.txt"))
        if len(matches) == 1:
            out_file = matches[0]
        else:
            raise RuntimeError(f"Expected Py4CAtS output not found for {tag}.")

    wavelength_nm, xs_cm2 = parse_py4cats_ascii(out_file)
    np.savez(npz_file, wavelength_nm=wavelength_nm, cross_section_cm2=xs_cm2)
    out_file.unlink(missing_ok=True)
    pt_file.unlink(missing_ok=True)
    print(f"Saved {npz_file.name} ({len(wavelength_nm)} points)")
    return wavelength_nm, xs_cm2


def build_spectra():
    wide_wn_min = float(nm_to_cm1(LAMBDA_MAX_NM))
    wide_wn_max = float(nm_to_cm1(LAMBDA_MIN_NM))
    line_file = prepare_line_file(
        wide_wn_min - HITRAN_MARGIN_CM1,
        wide_wn_max + HITRAN_MARGIN_CM1,
    )

    lambda_on_nm = float(cm1_to_nm(W_ON_CM1))
    lambda_off_nm = float(cm1_to_nm(W_OFF_CM1))
    inset_min_nm = min(lambda_on_nm, lambda_off_nm) - INSET_HALF_WIDTH_NM
    inset_max_nm = max(lambda_on_nm, lambda_off_nm) + INSET_HALF_WIDTH_NM
    inset_wn_min = float(nm_to_cm1(inset_max_nm))
    inset_wn_max = float(nm_to_cm1(inset_min_nm))

    wide_wl, wide_xs = run_xs_calc(
        "wide_700_1000nm",
        wide_wn_min,
        wide_wn_max,
        WIDE_SAMPLING_RATE,
        line_file,
    )
    inset_wl, inset_xs = run_xs_calc(
        "inset_online_offline",
        inset_wn_min,
        inset_wn_max,
        INSET_SAMPLING_RATE,
        line_file,
    )

    out_path = WORK / "h2o_wide_spectrum_700_1000nm.npz"
    np.savez(
        out_path,
        wide_wavelength_nm=wide_wl,
        wide_cross_section_cm2=wide_xs,
        inset_wavelength_nm=inset_wl,
        inset_cross_section_cm2=inset_xs,
        lambda_on_nm=np.array(lambda_on_nm),
        lambda_off_nm=np.array(lambda_off_nm),
        w_on_cm1=np.array(W_ON_CM1),
        w_off_cm1=np.array(W_OFF_CM1),
        pressure_hpa=np.array(P_HPA),
        temperature_k=np.array(T_K),
    )
    print(f"Saved {out_path}")
    return wide_wl, wide_xs, inset_wl, inset_xs, lambda_on_nm, lambda_off_nm


def plot_spectrum(wide_wl, wide_xs, inset_wl, inset_xs, lambda_on_nm, lambda_off_nm):
    fig, ax = plt.subplots(figsize=(7.1, 4.2), constrained_layout=True)
    color = "#2ec7d3"
    ax.plot(wide_wl, wide_xs, color=color, lw=0.8)
    ax.set_xlim(LAMBDA_MIN_NM, LAMBDA_MAX_NM)
    ax.set_ylim(0.0, np.nanmax(wide_xs) * 1.05)
    ax.set_xlabel("Wavelength (nm)")
    ax.set_ylabel(r"Absorption cross-section (cm$^2$ molecule$^{-1}$)")
    ax.text(0.015, 0.95, "(a)", transform=ax.transAxes, va="top", fontsize=12)
    ax.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2), useMathText=True)

    inset = ax.inset_axes([0.18, 0.43, 0.48, 0.47])
    inset.plot(inset_wl, inset_xs, color=color, lw=1.5)
    inset.axvline(lambda_on_nm, color="#e24a33", lw=1.2, label=r"$\lambda_\mathrm{on}$")
    inset.axvline(lambda_off_nm, color="#e6ab02", lw=1.2, label=r"$\lambda_\mathrm{off}$")
    inset.set_xlim(inset_wl.min(), inset_wl.max())
    inset.set_ylim(0.0, np.nanmax(inset_xs) * 1.12)
    inset.set_xlabel("Wavelength (nm)", fontsize=9)
    inset.set_ylabel(r"$\sigma$ (cm$^2$)", fontsize=9)
    inset.tick_params(labelsize=8)
    inset.ticklabel_format(axis="y", style="sci", scilimits=(-2, 2), useMathText=True)
    inset.text(0.02, 0.93, "(b)", transform=inset.transAxes, va="top", fontsize=11)
    inset.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0.08, 1.0))

    sigma_on = float(np.interp(lambda_on_nm, inset_wl, inset_xs))
    sigma_off = float(np.interp(lambda_off_nm, inset_wl, inset_xs))

    def sci_math(value):
        mantissa, exponent = f"{value:.3e}".split("e")
        return rf"${mantissa}\times10^{{{int(exponent)}}}$"

    table = ax.table(
        cellText=[
            [r"$\lambda_\mathrm{on}$", f"{lambda_on_nm:.4f}", sci_math(sigma_on)],
            [r"$\lambda_\mathrm{off}$", f"{lambda_off_nm:.4f}", sci_math(sigma_off)],
        ],
        colLabels=["Channel", r"$\lambda$ (nm)", r"$\sigma$ (cm$^2$ molecule$^{-1}$)"],
        cellLoc="center",
        colLoc="center",
        colWidths=[0.23, 0.25, 0.50],
        bbox=[0.23, 0.12, 0.38, 0.16],
    )
    table.auto_set_font_size(False)
    table.set_fontsize(7.4)
    for (row, col), cell in table.get_celld().items():
        cell.set_edgecolor("#b8b8b8")
        cell.set_linewidth(0.45)
        cell.set_facecolor((1.0, 1.0, 1.0, 0.88))
        if row == 0:
            cell.set_text_props(weight="bold")
            cell.get_text().set_fontsize(7.0)

    out_path = FIGURES / "h2o_wide_absorption_700_1000nm.png"
    fig.savefig(out_path, dpi=250, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


def main():
    try:
        import py4cats  # noqa: F401
    except Exception as exc:
        cached = WORK / "h2o_wide_spectrum_700_1000nm.npz"
        if not cached.exists():
            raise SystemExit(
                "Py4CAtS is required to generate the spectrum cache for this script."
            ) from exc
        print(
            "Py4CAtS is not available in this Python environment; "
            f"using cached spectrum data: {cached}"
        )
        data = np.load(cached)
        plot_spectrum(
            data["wide_wavelength_nm"],
            data["wide_cross_section_cm2"],
            data["inset_wavelength_nm"],
            data["inset_cross_section_cm2"],
            float(data["lambda_on_nm"]),
            float(data["lambda_off_nm"]),
        )
        return

    write_numpy2_sitecustomize()
    spectra = build_spectra()
    plot_spectrum(*spectra)


if __name__ == "__main__":
    main()
