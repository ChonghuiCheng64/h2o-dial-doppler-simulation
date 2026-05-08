"""Shared H2O cross-section LUT loading and interpolation helpers."""

from pathlib import Path

import numpy as np
import scipy.io as sio
from scipy.interpolate import RegularGridInterpolator

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"

PY4CATS_FULL_DIR = DATA / "py4cats_full_lut"
PY4CATS_AXES_PATH = PY4CATS_FULL_DIR / "h2o_py4cats_full_lut_axes.npz"
PY4CATS_XS_PATH = PY4CATS_FULL_DIR / "h2o_py4cats_full_xs_float32.npy"
PY4CATS_PROGRESS_PATH = PY4CATS_FULL_DIR / "build_progress.npz"

MATLAB_LUT_PATH = DATA / "c03Lookuptable_H2O_Half.mat"


def _pressure_to_pa(pre):
    pre = np.asarray(pre, dtype=float).squeeze()
    if pre.max() < 1100.0:
        pre = pre * 100.0
    return pre


def py4cats_full_lut_is_complete():
    if not (PY4CATS_AXES_PATH.exists() and PY4CATS_XS_PATH.exists()):
        return False
    if not PY4CATS_PROGRESS_PATH.exists():
        return False
    progress = np.load(PY4CATS_PROGRESS_PATH)
    return bool(np.all(progress["completed"]))


def load_h2o_lut(require_py4cats=True, mmap_mode="r"):
    """Load the active H2O LUT as (lut, wn_cm1, pressure_pa, temperature_k, source)."""
    if py4cats_full_lut_is_complete():
        axes = np.load(PY4CATS_AXES_PATH)
        lut = np.load(PY4CATS_XS_PATH, mmap_mode=mmap_mode)
        return (
            lut,
            axes["wavenumber_cm1"],
            axes["pressure_Pa"],
            axes["temperature_K"],
            "Py4CAtS full high-resolution LUT",
        )

    if require_py4cats:
        raise FileNotFoundError(
            "Missing complete Py4CAtS full-resolution LUT. Run "
            "scripts/10_build_py4cats_full_lut.py first."
        )

    mat = sio.loadmat(MATLAB_LUT_PATH)
    return (
        mat["Lookuptable_H2O_Half"],
        mat["Wavenumber"].squeeze().astype(float),
        _pressure_to_pa(mat["Pre"]),
        mat["Tem"].squeeze().astype(float),
        "original MATLAB LUT",
    )


def bracket_axis(axis, targets, gap_factor=10.0):
    """Return bracketing indices and linear weights for an ascending axis.

    If a target falls outside a stored window, or in the deliberate gap between
    the online and offline windows, it is clipped to the nearest stored node.
    That preserves the boundary-fill behavior used by the original scripts.
    """
    axis = np.asarray(axis, dtype=float)
    targets = np.asarray(targets, dtype=float)
    hi_raw = np.searchsorted(axis, targets, side="left")
    lo = np.empty_like(hi_raw)
    hi = np.empty_like(hi_raw)
    weight_hi = np.zeros_like(targets, dtype=float)

    below = hi_raw <= 0
    above = hi_raw >= len(axis)
    inside = ~(below | above)

    lo[below] = 0
    hi[below] = 0
    lo[above] = len(axis) - 1
    hi[above] = len(axis) - 1

    hi[inside] = hi_raw[inside]
    lo[inside] = hi_raw[inside] - 1

    if np.any(inside):
        diffs = np.diff(axis)
        small_diffs = diffs[diffs <= gap_factor * np.median(diffs)]
        typical_step = np.median(small_diffs) if small_diffs.size else np.median(diffs)
        gap_threshold = gap_factor * typical_step
        denom = axis[hi[inside]] - axis[lo[inside]]
        in_gap = denom > gap_threshold
        normal_idx = np.where(inside)[0][~in_gap]
        if normal_idx.size:
            d = axis[hi[normal_idx]] - axis[lo[normal_idx]]
            weight_hi[normal_idx] = (targets[normal_idx] - axis[lo[normal_idx]]) / d

        gap_idx = np.where(inside)[0][in_gap]
        if gap_idx.size:
            choose_hi = (axis[hi[gap_idx]] - targets[gap_idx]) < (
                targets[gap_idx] - axis[lo[gap_idx]])
            nearest = np.where(choose_hi, hi[gap_idx], lo[gap_idx])
            lo[gap_idx] = nearest
            hi[gap_idx] = nearest
            weight_hi[gap_idx] = 0.0
    return lo, hi, weight_hi


def interpolate_spectrum_pt(lut, pre_axis, tem_axis, wn_axis,
                            p_pa, t_k, wn_targets):
    """Trilinear interpolation at one pressure/temperature for many wavenumbers."""
    p = float(np.clip(p_pa, pre_axis.min(), pre_axis.max()))
    t = float(np.clip(t_k, tem_axis.min(), tem_axis.max()))
    wn_targets = np.asarray(wn_targets, dtype=float)

    ip = int(np.clip(np.searchsorted(pre_axis, p), 1, len(pre_axis) - 1))
    wp2 = (p - pre_axis[ip - 1]) / (pre_axis[ip] - pre_axis[ip - 1])
    wp1 = 1.0 - wp2

    it = int(np.clip(np.searchsorted(tem_axis, t), 1, len(tem_axis) - 1))
    wt2 = (t - tem_axis[it - 1]) / (tem_axis[it] - tem_axis[it - 1])
    wt1 = 1.0 - wt2

    iw0, iw1, ww = bracket_axis(wn_axis, wn_targets)
    ww0 = 1.0 - ww

    v00 = lut[ip - 1, it - 1, iw0] * ww0 + lut[ip - 1, it - 1, iw1] * ww
    v01 = lut[ip - 1, it,     iw0] * ww0 + lut[ip - 1, it,     iw1] * ww
    v10 = lut[ip,     it - 1, iw0] * ww0 + lut[ip,     it - 1, iw1] * ww
    v11 = lut[ip,     it,     iw0] * ww0 + lut[ip,     it,     iw1] * ww

    return wp1 * wt1 * v00 + wp1 * wt2 * v01 + wp2 * wt1 * v10 + wp2 * wt2 * v11


def interpolate_pt_grid_at_wavenumber(lut, pre_axis, tem_axis, wn_axis,
                                      pressure_pa, temperature_k,
                                      wn_target):
    """Evaluate a P/T grid at one wavenumber with linear wavenumber blending."""
    pressure_pa = np.asarray(pressure_pa, dtype=float)
    temperature_k = np.asarray(temperature_k, dtype=float)
    p_clip = np.clip(pressure_pa, pre_axis.min(), pre_axis.max())
    t_clip = np.clip(temperature_k, tem_axis.min(), tem_axis.max())
    pp, tt = np.meshgrid(p_clip, t_clip, indexing="ij")
    pts = np.column_stack([pp.ravel(), tt.ravel()])

    iw0, iw1, ww = bracket_axis(wn_axis, np.array([wn_target], dtype=float))
    iw0 = int(iw0[0])
    iw1 = int(iw1[0])
    ww = float(ww[0])

    interp0 = RegularGridInterpolator(
        (pre_axis, tem_axis), np.asarray(lut[:, :, iw0]),
        method="linear", bounds_error=False, fill_value=None)
    interp1 = RegularGridInterpolator(
        (pre_axis, tem_axis), np.asarray(lut[:, :, iw1]),
        method="linear", bounds_error=False, fill_value=None)
    values = (1.0 - ww) * interp0(pts) + ww * interp1(pts)
    return values.reshape(len(pressure_pa), len(temperature_k))
