"""Build the full-range high-resolution H2O cross-section LUT with Py4CAtS.

The output reproduces the two wavenumber windows of the original MATLAB LUT,
without filling the large gap between them. Cross sections are saved as a
float32 .npy memmap so downstream scripts can load the LUT without reading
several GiB into memory.

Outputs
-------
data/py4cats_full_lut/h2o_py4cats_full_xs_float32.npy
data/py4cats_full_lut/h2o_py4cats_full_lut_axes.npz
data/py4cats_full_lut/build_progress.npz
"""

import argparse
import http.client
import os
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import scipy.io as sio

from h2o_lut import (
    DATA,
    MATLAB_LUT_PATH,
    PY4CATS_AXES_PATH,
    PY4CATS_FULL_DIR,
    PY4CATS_PROGRESS_PATH,
    PY4CATS_XS_PATH,
    py4cats_full_lut_is_complete,
)

sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).parent.parent
PY4CATS_FULL_DIR.mkdir(parents=True, exist_ok=True)

C_CM_PER_S = 2.99792458e10
TARGET_STEP_CM1 = 1.3e-5
DEFAULT_SAMPLING_RATE = 2000.0
DEFAULT_HITRAN_MARGIN_CM1 = 10.0
GAP_FACTOR = 10.0


def parse_args(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sampling-rate", type=float, default=DEFAULT_SAMPLING_RATE,
        help="Py4CAtS grid sampling rate; 2000 gave about 0.39 MHz in validation.")
    parser.add_argument(
        "--hitran-margin-cm1", type=float, default=DEFAULT_HITRAN_MARGIN_CM1,
        help="Line-list margin around the full original LUT range.")
    parser.add_argument(
        "--pressure-start", type=int, default=0,
        help="First pressure index to build, useful for resuming/debugging.")
    parser.add_argument(
        "--pressure-stop", type=int, default=None,
        help="Exclusive pressure index stop. Defaults to all pressures.")
    parser.add_argument(
        "--force", action="store_true",
        help="Recreate the output array and progress file from scratch.")
    parser.add_argument(
        "--keep-ascii", action="store_true",
        help="Keep per-batch Py4CAtS ASCII files after they are parsed.")
    return parser.parse_args(argv)


def py4cats_available():
    try:
        import py4cats  # noqa: F401
        return True
    except Exception:
        return False


def write_numpy2_sitecustomize():
    """Patch Py4CAtS 4.0.0 for NumPy 2.x subprocesses."""
    patch = PY4CATS_FULL_DIR / "sitecustomize.py"
    patch.write_text(
        "import numpy as _np\n"
        "if not hasattr(_np, 'product'):\n"
        "    _np.product = _np.prod\n",
        encoding="ascii",
    )


def run_module(module, args, log_path=None):
    env = os.environ.copy()
    env["PYTHONPATH"] = (
        str(PY4CATS_FULL_DIR)
        if not env.get("PYTHONPATH")
        else str(PY4CATS_FULL_DIR) + os.pathsep + env["PYTHONPATH"]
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
        print(f"Command failed; tail of {log_path}:")
        text = Path(log_path).read_text(encoding="utf-8", errors="replace")
        print("\n".join(text.splitlines()[-40:]))
        raise subprocess.CalledProcessError(proc.returncode, cmd)


def safe_float(value):
    return f"{value:.4f}".replace(".", "p").replace("-", "m")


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
        with urllib.request.urlopen(url, timeout=180) as response:
            raw = response.read()
    except http.client.IncompleteRead as err:
        raw = err.partial
        print("WARNING: HITRAN response ended early; using partial response.")
    text = raw.decode("utf-8", errors="replace")
    if not text.strip() or "Error" in text[:200]:
        raise RuntimeError("HITRAN API returned an empty/error response.")
    hitran_file.write_text(text, encoding="ascii")
    print(f"Saved {hitran_file.name} ({hitran_file.stat().st_size} bytes)")


def pressure_to_pa(pre):
    pre = np.asarray(pre, dtype=float).squeeze()
    if pre.max() < 1100.0:
        pre *= 100.0
    return pre


def load_matlab_axes():
    mat = sio.loadmat(MATLAB_LUT_PATH, variable_names=["Pre", "Tem", "Wavenumber"])
    pressure_pa = pressure_to_pa(mat["Pre"])
    temperature_k = mat["Tem"].squeeze().astype(float)
    wavenumber_cm1 = mat["Wavenumber"].squeeze().astype(float)
    return pressure_pa, temperature_k, wavenumber_cm1


def original_wavenumber_segments(wn):
    diffs = np.diff(wn)
    threshold = GAP_FACTOR * np.median(diffs)
    gaps = np.where(diffs > threshold)[0]
    starts = np.r_[0, gaps + 1]
    ends = np.r_[gaps, len(wn) - 1]
    return [(float(wn[s]), float(wn[e]), int(s), int(e)) for s, e in zip(starts, ends)]


def high_res_axis_for_segment(start, stop):
    n = int(np.ceil((stop - start) / TARGET_STEP_CM1)) + 1
    return np.linspace(start, stop, n, dtype=np.float64)


def build_wavenumber_axis(original_wn):
    segments = original_wavenumber_segments(original_wn)
    axes = [high_res_axis_for_segment(start, stop) for start, stop, _, _ in segments]
    slices = []
    cursor = 0
    for axis in axes:
        slices.append(slice(cursor, cursor + len(axis)))
        cursor += len(axis)
    combined = np.concatenate(axes)
    return segments, axes, slices, combined


def save_axes(pressure_pa, temperature_k, wavenumber_cm1, segments, slices,
              original_wn, args):
    segment_bounds = np.array([[seg[0], seg[1]] for seg in segments], dtype=float)
    segment_slices = np.array([[sl.start, sl.stop] for sl in slices], dtype=int)
    np.savez(
        PY4CATS_AXES_PATH,
        pressure_Pa=pressure_pa,
        pressure_hPa=pressure_pa / 100.0,
        temperature_K=temperature_k,
        wavenumber_cm1=wavenumber_cm1,
        segment_bounds_cm1=segment_bounds,
        segment_slices=segment_slices,
        original_wavenumber_cm1=original_wn,
        target_step_cm1=np.array(TARGET_STEP_CM1),
        target_step_MHz=np.array(TARGET_STEP_CM1 * C_CM_PER_S / 1e6),
        py4cats_sampling_rate=np.array(args.sampling_rate),
        hitran_margin_cm1=np.array(args.hitran_margin_cm1),
    )
    print(f"Saved axes: {PY4CATS_AXES_PATH}")


def open_or_create_lut(shape, force=False):
    if force:
        for path in [PY4CATS_XS_PATH, PY4CATS_PROGRESS_PATH, PY4CATS_AXES_PATH]:
            if path.exists():
                path.unlink()

    if PY4CATS_XS_PATH.exists():
        arr = np.load(PY4CATS_XS_PATH, mmap_mode="r+")
        if arr.shape != shape or arr.dtype != np.float32:
            raise RuntimeError(
                f"Existing LUT array has shape {arr.shape}, dtype {arr.dtype}; "
                f"expected {shape}, float32. Use --force to recreate."
            )
        return arr

    print(f"Creating {PY4CATS_XS_PATH} with shape {shape}, dtype float32")
    return np.lib.format.open_memmap(
        PY4CATS_XS_PATH, mode="w+", dtype=np.float32, shape=shape)


def load_or_create_progress(n_segments, n_pressure, force=False):
    if force and PY4CATS_PROGRESS_PATH.exists():
        PY4CATS_PROGRESS_PATH.unlink()
    if PY4CATS_PROGRESS_PATH.exists():
        progress = np.load(PY4CATS_PROGRESS_PATH)
        completed = progress["completed"].astype(bool)
        if completed.shape != (n_segments, n_pressure):
            raise RuntimeError(
                f"Existing progress shape {completed.shape}; expected "
                f"{(n_segments, n_pressure)}. Use --force to recreate."
            )
        return completed
    return np.zeros((n_segments, n_pressure), dtype=bool)


def save_progress(completed):
    np.savez(PY4CATS_PROGRESS_PATH, completed=completed)


def write_pt_file(pressure_hpa, temperature_k, pressure_index):
    pt_file = PY4CATS_FULL_DIR / f"pt_p{pressure_index:02d}.txt"
    rows = [f"{pressure_hpa:.8g} {t_k:.8g}" for t_k in temperature_k]
    pt_file.write_text("\n".join(rows) + "\n", encoding="ascii")
    return pt_file


def expected_xs_file(pressure_index, segment_index):
    return PY4CATS_FULL_DIR / f"H2O_xs_p{pressure_index:02d}_s{segment_index}.txt"


def xs_pattern(pressure_index, segment_index):
    return str(PY4CATS_FULL_DIR / f"*_xs_p{pressure_index:02d}_s{segment_index}.txt")


def parse_py4cats_ascii(xs_file, n_pairs):
    arr = np.loadtxt(xs_file, comments="#")
    if arr.ndim != 2 or arr.shape[1] != n_pairs + 1:
        raise RuntimeError(
            f"Unexpected Py4CAtS table shape {arr.shape}; expected "
            f"(n_wavenumber, {n_pairs + 1})."
        )
    return arr[:, 0].astype(float), arr[:, 1:].astype(float)


def interp_columns_to_target(src_wn, src_values, target_wn):
    out = np.empty((src_values.shape[1], len(target_wn)), dtype=np.float32)
    for j in range(src_values.shape[1]):
        out[j, :] = np.interp(target_wn, src_wn, src_values[:, j]).astype(np.float32)
    return out


def prepare_line_file(segments, args):
    wn_min = min(seg[0] for seg in segments) - args.hitran_margin_cm1
    wn_max = max(seg[1] for seg in segments) + args.hitran_margin_cm1
    hitran_file = PY4CATS_FULL_DIR / (
        f"hitran_h2o_full_{safe_float(wn_min)}_{safe_float(wn_max)}.par"
    )
    line_file = PY4CATS_FULL_DIR / "h2o_full_lines.vSEan"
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


def build_pressure_segment(lut, pressure_pa, temperature_k, segment_axis,
                           segment_slice, pressure_index, segment_index,
                           line_file, args):
    pressure_hpa = pressure_pa[pressure_index] / 100.0
    pt_file = write_pt_file(pressure_hpa, temperature_k, pressure_index)
    output_file = expected_xs_file(pressure_index, segment_index)
    for old in PY4CATS_FULL_DIR.glob(f"*_xs_p{pressure_index:02d}_s{segment_index}.txt"):
        old.unlink()

    log_path = PY4CATS_FULL_DIR / f"py4cats_p{pressure_index:02d}_s{segment_index}.log"
    run_module("py4cats.lbl.lbl2xs", [
        "-f", "a",
        "-o", xs_pattern(pressure_index, segment_index),
        "--pT", pt_file,
        "-x", f"{segment_axis[0]:.8f},{segment_axis[-1]:.8f}",
        "-s", f"{args.sampling_rate:.0f}",
        "-w", f"{args.hitran_margin_cm1:.3f}",
        line_file,
    ], log_path=log_path)
    if not output_file.exists():
        matches = list(PY4CATS_FULL_DIR.glob(f"*_xs_p{pressure_index:02d}_s{segment_index}.txt"))
        if len(matches) == 1:
            output_file = matches[0]
        else:
            raise RuntimeError(
                f"Expected Py4CAtS output not found for pressure {pressure_index}, "
                f"segment {segment_index}."
            )

    src_wn, src_values = parse_py4cats_ascii(output_file, len(temperature_k))
    lut[pressure_index, :, segment_slice] = interp_columns_to_target(
        src_wn, src_values, segment_axis)
    lut.flush()

    if not args.keep_ascii:
        output_file.unlink(missing_ok=True)
    pt_file.unlink(missing_ok=True)

    src_step_mhz = np.median(np.diff(src_wn)) * C_CM_PER_S / 1e6
    print(
        f"  Parsed {len(src_wn)} source wavenumbers "
        f"(median step {src_step_mhz:.3f} MHz) into "
        f"{len(segment_axis)} target nodes."
    )


def print_summary(pressure_pa, temperature_k, combined_wn, segments, slices):
    n_values = len(pressure_pa) * len(temperature_k) * len(combined_wn)
    print("Full Py4CAtS LUT target:")
    print(f"  Pressure nodes   : {len(pressure_pa)} "
          f"({pressure_pa.min()/100:.3g}-{pressure_pa.max()/100:.3g} hPa)")
    print(f"  Temperature nodes: {len(temperature_k)} "
          f"({temperature_k.min():.1f}-{temperature_k.max():.1f} K)")
    print(f"  Wavenumber nodes : {len(combined_wn)}")
    for i, (seg, sl) in enumerate(zip(segments, slices)):
        span_mhz = (seg[1] - seg[0]) * C_CM_PER_S / 1e6
        print(f"    segment {i}: {seg[0]:.8f}-{seg[1]:.8f} cm^-1, "
              f"{sl.stop - sl.start} nodes, span {span_mhz:.1f} MHz")
    print(f"  Target spacing   : {TARGET_STEP_CM1:.3e} cm^-1 "
          f"({TARGET_STEP_CM1 * C_CM_PER_S / 1e6:.3f} MHz)")
    print(f"  Float32 size     : {n_values * 4 / 1024**3:.2f} GiB")


def main(argv=None):
    args = parse_args([] if argv is None else argv)

    if py4cats_full_lut_is_complete() and not args.force:
        print("Complete Py4CAtS full-resolution LUT already exists; skipping build.")
        return

    if not py4cats_available():
        raise SystemExit(
            "Py4CAtS is not installed. Install the DLR wheel first, for example:\n"
            "python -m pip install --no-deps "
            "https://www.atmos.eoc.dlr.de/tools/Py4CAtS/"
            "py4cats-4.0.0-py3-none-any.whl"
        )

    write_numpy2_sitecustomize()
    pressure_pa, temperature_k, original_wn = load_matlab_axes()
    segments, segment_axes, segment_slices, combined_wn = build_wavenumber_axis(original_wn)
    print_summary(pressure_pa, temperature_k, combined_wn, segments, segment_slices)

    shape = (len(pressure_pa), len(temperature_k), len(combined_wn))
    lut = open_or_create_lut(shape, force=args.force)
    save_axes(pressure_pa, temperature_k, combined_wn, segments, segment_slices,
              original_wn, args)
    completed = load_or_create_progress(len(segment_axes), len(pressure_pa),
                                        force=args.force)
    line_file = prepare_line_file(segments, args)

    pressure_stop = len(pressure_pa) if args.pressure_stop is None else args.pressure_stop
    pressure_start = max(0, args.pressure_start)
    pressure_stop = min(len(pressure_pa), pressure_stop)

    total_jobs = len(segment_axes) * max(0, pressure_stop - pressure_start)
    done_jobs = 0
    t0 = time.time()
    for ip in range(pressure_start, pressure_stop):
        for iseg, (segment_axis, segment_slice) in enumerate(zip(segment_axes, segment_slices)):
            if completed[iseg, ip]:
                print(f"Skipping pressure {ip}, segment {iseg}; already complete.")
                done_jobs += 1
                continue

            print(
                f"\nBuilding pressure index {ip}/{len(pressure_pa)-1} "
                f"({pressure_pa[ip]/100:.3g} hPa), segment {iseg} "
                f"[{segment_axis[0]:.6f}, {segment_axis[-1]:.6f}] cm^-1"
            )
            build_pressure_segment(
                lut, pressure_pa, temperature_k, segment_axis, segment_slice,
                ip, iseg, line_file, args)
            completed[iseg, ip] = True
            save_progress(completed)

            done_jobs += 1
            elapsed = time.time() - t0
            rate = elapsed / max(done_jobs, 1)
            remaining = max(total_jobs - done_jobs, 0) * rate
            print(f"  Progress in selected range: {done_jobs}/{total_jobs}; "
                  f"elapsed {elapsed/60:.1f} min, ETA {remaining/60:.1f} min")

    if np.all(completed):
        print("\nPy4CAtS full-resolution LUT build complete.")
    else:
        remaining = int(np.size(completed) - np.count_nonzero(completed))
        print(f"\nPartial build saved. Remaining pressure/segment jobs: {remaining}")


if __name__ == "__main__":
    main(sys.argv[1:])
