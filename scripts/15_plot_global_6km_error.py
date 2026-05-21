"""Plot global 6 km Doppler-induced H2O DIAL retrieval diagnostics.

The figure uses ERA5 pressure-level monthly means at 1 degree resolution:
temperature, specific humidity, and geopotential. The fields are
interpolated to a fixed geopotential height of 6 km. The representative
spaceborne Doppler case follows the main text:

    v = 7000 m s^-1, theta = 0.1 mrad, Rayleigh-Doppler broadening enabled

Outputs
-------
data/era5_pressure_levels_monthly_<year>_1deg.nc
data/global_6km_doppler_error_<year>_annual_rd.npz
figures/global_6km_doppler_error_annual_rd.png
"""

from __future__ import annotations

import argparse
import shutil
import sys
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from cartopy import crs as ccrs
from cartopy.util import add_cyclic_point
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import gaussian_filter1d

from h2o_lut import bracket_axis, load_h2o_lut

sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"
FIGURES = ROOT / "figures"
DATA.mkdir(exist_ok=True)
FIGURES.mkdir(exist_ok=True)

C_M_PER_S = 2.99792458e8
C_CM_PER_S = 2.99792458e10
G0 = 9.80665
R_GAS = 8.314
M_AIR = 0.02897
EPSILON = 0.622

W_ON_CM1 = 12151.8102
W_OFF_CM1 = 12153.976
DEFAULT_SPACEBORNE_V_M_S = 7000.0
DEFAULT_THETA_MRAD = 0.1
TARGET_HEIGHT_M = 6000.0
RD_WIDE_MHZ = 3500.0
RD_STEP_MHZ = 1.0

PRESSURE_LEVELS_HPA = [
    "1000", "975", "950", "925", "900", "875", "850", "825", "800",
    "775", "750", "700", "650", "600", "550", "500", "450", "400",
    "350", "300", "250", "225", "200",
]

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 10,
    "axes.linewidth": 0.8,
    "figure.dpi": 150,
})


def mhz_to_cm1(freq_mhz: float) -> float:
    return freq_mhz * 1e6 / C_CM_PER_S


def spaceborne_shift_mhz(v_m_s: float, theta_mrad: float) -> float:
    theta_rad = theta_mrad * 1e-3
    nu0_hz = W_ON_CM1 * C_CM_PER_S
    return 2.0 * v_m_s * theta_rad / C_M_PER_S * nu0_hz / 1e6


def rd_sigma_mhz(nu0_cm1: float, temperature_k: float) -> float:
    nu0_hz = nu0_cm1 * C_CM_PER_S
    return (2.0 * nu0_hz / C_M_PER_S) * np.sqrt(
        R_GAS * temperature_k / M_AIR) / 1e6


def era5_pressure_path(year: int, grid_deg: float) -> Path:
    grid_tag = f"{grid_deg:g}".replace(".", "p")
    return DATA / f"era5_pressure_levels_monthly_{year}_{grid_tag}deg.nc"


def rd_cache_path(theta_mrad: float, velocity_m_s: float) -> Path:
    theta_tag = f"{theta_mrad:g}".replace(".", "p")
    v_tag = f"{velocity_m_s:g}".replace(".", "p")
    return DATA / f"global_surface_rd_pt_cache_v{v_tag}_theta{theta_tag}.npz"


def download_era5_pressure_monthly(target: Path, year: int, grid_deg: float) -> None:
    if target.exists():
        print(f"Found cached ERA5 pressure-level file: {target}")
        return

    try:
        import cdsapi
    except ImportError as exc:
        raise RuntimeError(
            "cdsapi is not installed. Install it or manually download ERA5 "
            "monthly pressure-level data from "
            "https://cds.climate.copernicus.eu/datasets/"
            "reanalysis-era5-pressure-levels-monthly-means"
        ) from exc

    request = {
        "product_type": ["monthly_averaged_reanalysis"],
        "variable": ["temperature", "specific_humidity", "geopotential"],
        "pressure_level": PRESSURE_LEVELS_HPA,
        "year": [str(year)],
        "month": [f"{m:02d}" for m in range(1, 13)],
        "time": ["00:00"],
        "area": [90, -180, -90, 180],
        "grid": [grid_deg, grid_deg],
        "data_format": "netcdf",
        "download_format": "unarchived",
    }

    print("Downloading ERA5 monthly pressure-level data via CDS API...")
    print(f"  year: {year}; levels: 200-1000 hPa; grid: {grid_deg:g} degree")
    client = cdsapi.Client()
    client.retrieve(
        "reanalysis-era5-pressure-levels-monthly-means",
        request,
        str(target),
    )
    print(f"Saved {target}")


def time_coord_name(ds: xr.Dataset) -> str:
    for name in ("valid_time", "time"):
        if name in ds.coords:
            return name
    raise KeyError("Could not find ERA5 time coordinate.")


def level_coord_name(ds: xr.Dataset) -> str:
    for name in ("pressure_level", "level", "isobaricInhPa"):
        if name in ds.coords:
            return name
    raise KeyError("Could not find ERA5 pressure-level coordinate.")


def var_name(ds: xr.Dataset, candidates: tuple[str, ...]) -> str:
    for name in candidates:
        if name in ds:
            return name
    raise KeyError(f"Could not find any variable among {candidates}.")


def ascii_read_path(path: Path) -> Path:
    try:
        str(path).encode("ascii")
        return path
    except UnicodeEncodeError:
        read_path = Path(tempfile.gettempdir()) / path.name
        if (not read_path.exists()) or read_path.stat().st_size != path.stat().st_size:
            shutil.copy2(path, read_path)
        print(f"Reading ERA5 through temporary ASCII path: {read_path}")
        return read_path


def interpolate_to_height(
    z_m: np.ndarray,
    values: np.ndarray,
    target_m: float,
    log_values: bool = False,
    floor: float = 1e-12,
) -> np.ndarray:
    """Column-wise linear interpolation from pressure levels to target height."""
    z_m = np.asarray(z_m, dtype=np.float64)
    values = np.asarray(values, dtype=np.float64)
    if log_values:
        interp_values = np.log(np.maximum(values, floor))
    else:
        interp_values = values

    out = np.full(z_m.shape[:1] + z_m.shape[2:], np.nan, dtype=np.float64)
    used = np.zeros(out.shape, dtype=bool)

    for k in range(z_m.shape[1] - 1):
        z0 = z_m[:, k, :, :]
        z1 = z_m[:, k + 1, :, :]
        v0 = interp_values[:, k, :, :]
        v1 = interp_values[:, k + 1, :, :]
        dz = z1 - z0
        valid = (
            np.isfinite(z0) & np.isfinite(z1) &
            np.isfinite(v0) & np.isfinite(v1) &
            (np.abs(dz) > 1e-6)
        )
        between = valid & (
            ((target_m >= z0) & (target_m <= z1)) |
            ((target_m >= z1) & (target_m <= z0))
        )
        fill = between & (~used)
        if not np.any(fill):
            continue
        weight = (target_m - z0) / dz
        candidate = v0 + weight * (v1 - v0)
        out[fill] = candidate[fill]
        used[fill] = True

    if log_values:
        out = np.exp(out)
    return out


def open_era5_6km_monthly(
    path: Path,
    year: int,
    target_height_m: float,
) -> tuple[np.ndarray, np.ndarray, dict[str, np.ndarray]]:
    ds = xr.open_dataset(ascii_read_path(path))
    if "expver" in ds.dims:
        ds = ds.mean("expver", skipna=True)

    t_name = var_name(ds, ("t", "temperature"))
    q_name = var_name(ds, ("q", "specific_humidity"))
    z_name = var_name(ds, ("z", "geopotential"))
    time_name = time_coord_name(ds)
    lev_name = level_coord_name(ds)

    months = ds[time_name].dt.strftime("%Y-%m")
    wanted = [f"{year}-{month:02d}" for month in range(1, 13)]
    mask = months.isin(wanted)
    if int(mask.sum()) != len(wanted):
        found = months.where(mask, drop=True).values.tolist()
        raise RuntimeError(
            f"Expected 12 monthly pressure-level fields for {year}, found {found}."
        )

    sds = ds.where(mask, drop=True)
    lat = sds["latitude"].values
    lon = sds["longitude"].values
    pressure_hpa = sds[lev_name].values.astype(np.float64)

    dims = (time_name, lev_name, "latitude", "longitude")
    temperature = sds[t_name].transpose(*dims).values.astype(np.float64)
    specific_humidity = sds[q_name].transpose(*dims).values.astype(np.float64)
    geopotential_height = (
        sds[z_name].transpose(*dims).values.astype(np.float64) / G0
    )
    ds.close()

    level_order = np.argsort(np.nanmean(geopotential_height, axis=(0, 2, 3)))
    z_sorted = geopotential_height[:, level_order, :, :]
    t_sorted = temperature[:, level_order, :, :]
    q_sorted = specific_humidity[:, level_order, :, :]
    p_sorted = pressure_hpa[level_order] * 100.0
    logp = np.broadcast_to(
        np.log(p_sorted)[None, :, None, None],
        z_sorted.shape,
    )

    pressure_pa = np.exp(interpolate_to_height(
        z_sorted, logp, target_height_m, log_values=False))
    temperature_k = interpolate_to_height(
        z_sorted, t_sorted, target_height_m, log_values=False)
    specific_humidity_kgkg = interpolate_to_height(
        z_sorted, q_sorted, target_height_m, log_values=True, floor=1e-12)

    return lat, lon, {
        "pressure_Pa_monthly": pressure_pa,
        "temperature_K_monthly": temperature_k,
        "specific_humidity_monthly": specific_humidity_kgkg,
    }


def dry_air_h2o_ppmv(specific_humidity: np.ndarray) -> np.ndarray:
    q = np.asarray(specific_humidity, dtype=np.float64)
    q = np.clip(q, 0.0, 0.5)
    with np.errstate(divide="ignore", invalid="ignore"):
        return 1e6 * q / (EPSILON * (1.0 - q))


def xs_at_wavenumber(
    lut,
    pre_axis: np.ndarray,
    tem_axis: np.ndarray,
    wn_axis: np.ndarray,
    pressure_pa: np.ndarray,
    temperature_k: np.ndarray,
    wn_target: float,
) -> np.ndarray:
    p = np.asarray(pressure_pa, dtype=float)
    t = np.asarray(temperature_k, dtype=float)
    shape = p.shape
    out = np.full(shape, np.nan, dtype=np.float64)
    finite = np.isfinite(p) & np.isfinite(t)
    if not np.any(finite):
        return out

    p_clip = np.clip(p[finite], pre_axis.min(), pre_axis.max())
    t_clip = np.clip(t[finite], tem_axis.min(), tem_axis.max())
    pts = np.column_stack([p_clip.ravel(), t_clip.ravel()])

    iw0, iw1, ww = bracket_axis(wn_axis, np.array([wn_target], dtype=float))
    iw0 = int(iw0[0])
    iw1 = int(iw1[0])
    ww = float(ww[0])

    interp0 = RegularGridInterpolator(
        (pre_axis, tem_axis),
        np.asarray(lut[:, :, iw0]),
        method="linear",
        bounds_error=False,
        fill_value=None,
    )
    interp1 = RegularGridInterpolator(
        (pre_axis, tem_axis),
        np.asarray(lut[:, :, iw1]),
        method="linear",
        bounds_error=False,
        fill_value=None,
    )
    values = (1.0 - ww) * interp0(pts) + ww * interp1(pts)
    out[finite] = values
    return out


def interpolate_spectrum_pair_pt(
    lut,
    pre_axis: np.ndarray,
    tem_axis: np.ndarray,
    wn_axis: np.ndarray,
    p_pa: float,
    t_k: float,
    wn_targets: np.ndarray,
) -> np.ndarray:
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
    v01 = lut[ip - 1, it, iw0] * ww0 + lut[ip - 1, it, iw1] * ww
    v10 = lut[ip, it - 1, iw0] * ww0 + lut[ip, it - 1, iw1] * ww
    v11 = lut[ip, it, iw0] * ww0 + lut[ip, it, iw1] * ww

    return wp1 * wt1 * v00 + wp1 * wt2 * v01 + wp2 * wt1 * v10 + wp2 * wt2 * v11


def build_or_load_rd_pt_cache(
    lut,
    pre_axis: np.ndarray,
    tem_axis: np.ndarray,
    wn_axis: np.ndarray,
    theta_mrad: float,
    velocity_m_s: float,
) -> tuple[np.ndarray, np.ndarray, float]:
    dnu_mhz = spaceborne_shift_mhz(velocity_m_s, theta_mrad)
    out_path = rd_cache_path(theta_mrad, velocity_m_s)
    if out_path.exists():
        cache = np.load(out_path)
        if (
            np.array_equal(cache["pressure_Pa"], pre_axis)
            and np.array_equal(cache["temperature_K"], tem_axis)
            and np.isclose(float(cache["delta_nu_mhz"]), dnu_mhz)
        ):
            print(f"Found cached RD P-T fields: {out_path}")
            return cache["xs_on0_rd"], cache["xs_onD_rd"], dnu_mhz
        print(f"Ignoring stale RD cache: {out_path}")

    print("Building Rayleigh-Doppler P-T cache for online cross section...")
    wide_mhz = np.arange(-RD_WIDE_MHZ, RD_WIDE_MHZ + 1e-9, RD_STEP_MHZ)
    wn_wide = W_ON_CM1 + mhz_to_cm1(wide_mhz)
    zero_idx = int(np.argmin(np.abs(wide_mhz)))

    xs_on0_rd = np.zeros((len(pre_axis), len(tem_axis)), dtype=np.float32)
    xs_onD_rd = np.zeros((len(pre_axis), len(tem_axis)), dtype=np.float32)
    for it, temp_k in enumerate(tem_axis):
        sigma_idx = rd_sigma_mhz(W_ON_CM1, float(temp_k)) / RD_STEP_MHZ
        for ip, pressure_pa in enumerate(pre_axis):
            xs_wide = interpolate_spectrum_pair_pt(
                lut, pre_axis, tem_axis, wn_axis,
                float(pressure_pa), float(temp_k), wn_wide)
            xs_rd = gaussian_filter1d(xs_wide, sigma=sigma_idx, mode="nearest")
            xs_on0_rd[ip, it] = xs_rd[zero_idx]
            xs_onD_rd[ip, it] = np.interp(dnu_mhz, wide_mhz, xs_rd)
        if (it + 1) % 25 == 0 or it == 0 or it + 1 == len(tem_axis):
            print(f"  temperature {it + 1:3d}/{len(tem_axis)}: T={temp_k:.1f} K")

    np.savez_compressed(
        out_path,
        pressure_Pa=pre_axis,
        temperature_K=tem_axis,
        delta_nu_mhz=np.array(dnu_mhz),
        theta_mrad=np.array(theta_mrad),
        velocity_m_s=np.array(velocity_m_s),
        rd_wide_mhz=np.array(RD_WIDE_MHZ),
        rd_step_mhz=np.array(RD_STEP_MHZ),
        xs_on0_rd=xs_on0_rd,
        xs_onD_rd=xs_onD_rd,
    )
    print(f"Saved {out_path}")
    return xs_on0_rd, xs_onD_rd, dnu_mhz


def xs_from_pt_field(
    field: np.ndarray,
    pre_axis: np.ndarray,
    tem_axis: np.ndarray,
    pressure_pa: np.ndarray,
    temperature_k: np.ndarray,
) -> np.ndarray:
    p = np.asarray(pressure_pa, dtype=float)
    t = np.asarray(temperature_k, dtype=float)
    shape = p.shape
    out = np.full(shape, np.nan, dtype=np.float64)
    finite = np.isfinite(p) & np.isfinite(t)
    if not np.any(finite):
        return out

    p_clip = np.clip(p[finite], pre_axis.min(), pre_axis.max())
    t_clip = np.clip(t[finite], tem_axis.min(), tem_axis.max())
    pts = np.column_stack([p_clip.ravel(), t_clip.ravel()])
    interp = RegularGridInterpolator(
        (pre_axis, tem_axis),
        np.asarray(field),
        method="linear",
        bounds_error=False,
        fill_value=None,
    )
    out[finite] = interp(pts)
    return out


def compute_epsilon_fraction(
    pressure_pa: np.ndarray,
    temperature_k: np.ndarray,
    theta_mrad: float,
    velocity_m_s: float,
    use_rayleigh_doppler: bool,
) -> tuple[np.ndarray, float]:
    lut, wn, pre, tem, source = load_h2o_lut(require_py4cats=True)
    print(f"LUT source: {source}")

    dnu_mhz = spaceborne_shift_mhz(velocity_m_s, theta_mrad)
    dwn = mhz_to_cm1(dnu_mhz)
    print(
        f"Spaceborne scenario: v={velocity_m_s:g} m/s, "
        f"theta={theta_mrad:g} mrad, Delta_nu={dnu_mhz:.3f} MHz"
    )

    if use_rayleigh_doppler:
        xs_on0_rd_pt, xs_onD_rd_pt, dnu_mhz = build_or_load_rd_pt_cache(
            lut, pre, tem, wn, theta_mrad, velocity_m_s)
        xs_on0 = xs_from_pt_field(xs_on0_rd_pt, pre, tem, pressure_pa, temperature_k)
        xs_on_d = xs_from_pt_field(xs_onD_rd_pt, pre, tem, pressure_pa, temperature_k)
        print("Rayleigh-Doppler broadening: ON for online cross section")
    else:
        xs_on0 = xs_at_wavenumber(lut, pre, tem, wn, pressure_pa, temperature_k, W_ON_CM1)
        xs_on_d = xs_at_wavenumber(
            lut, pre, tem, wn, pressure_pa, temperature_k, W_ON_CM1 + dwn)
        print("Rayleigh-Doppler broadening: OFF")

    xs_off0 = xs_at_wavenumber(lut, pre, tem, wn, pressure_pa, temperature_k, W_OFF_CM1)
    xs_off_d = xs_at_wavenumber(
        lut, pre, tem, wn, pressure_pa, temperature_k, W_OFF_CM1 + dwn)

    delta0 = xs_on0 - xs_off0
    delta_d = xs_on_d - xs_off_d
    with np.errstate(divide="ignore", invalid="ignore"):
        eps = np.where(np.abs(delta0) > 1e-40, delta_d / delta0 - 1.0, np.nan)
    finite = eps[np.isfinite(eps)]
    print(
        f"  epsilon_N at 6 km: min={np.nanmin(finite) * 100:+.4f}%, "
        f"median={np.nanmedian(finite) * 100:+.4f}%, "
        f"max={np.nanmax(finite) * 100:+.4f}%"
    )
    return eps, dnu_mhz


def nice_upper(value: float) -> float:
    if not np.isfinite(value) or value <= 0:
        return 1.0
    exponent = np.floor(np.log10(value))
    base = value / 10 ** exponent
    for step in (1.0, 1.5, 2.0, 2.5, 5.0, 7.5, 10.0):
        if base <= step:
            return step * 10 ** exponent
    return 10 ** (exponent + 1)


def plot_global_6km(
    lat: np.ndarray,
    lon: np.ndarray,
    pressure_hpa: np.ndarray,
    temperature_k: np.ndarray,
    h2o_ppmv: np.ndarray,
    abs_error_ppmv: np.ndarray,
    out_name: str,
) -> None:
    panels = [
        {
            "label": "(a) Pressure at 6 km",
            "data": pressure_hpa,
            "cmap": "viridis_r",
            "vmin": np.nanmin(pressure_hpa),
            "vmax": np.nanmax(pressure_hpa),
            "cbar": "Pressure (hPa)",
        },
        {
            "label": "(b) Temperature at 6 km",
            "data": temperature_k,
            "cmap": "RdYlBu_r",
            "vmin": np.nanmin(temperature_k),
            "vmax": np.nanmax(temperature_k),
            "cbar": "Temperature (K)",
        },
        {
            "label": r"(c) H$_2$O dry-air mixing ratio at 6 km",
            "data": h2o_ppmv,
            "cmap": "YlGnBu",
            "vmin": 0.0,
            "vmax": nice_upper(np.nanpercentile(h2o_ppmv, 99.5)),
            "cbar": r"H$_2$O dry-air mixing ratio (ppmv)",
        },
        {
            "label": r"(d) Absolute H$_2$O mixing-ratio error at 6 km",
            "data": abs_error_ppmv,
            "cmap": "YlOrRd",
            "vmin": 0.0,
            "vmax": nice_upper(np.nanmax(abs_error_ppmv)),
            "cbar": r"Absolute H$_2$O mixing-ratio error (ppmv)",
        },
    ]

    fig, axes = plt.subplots(
        2,
        2,
        figsize=(11.2, 6.4),
        subplot_kw={"projection": ccrs.Robinson()},
        constrained_layout=True,
    )
    for ax, panel in zip(axes.ravel(), panels):
        data, lon_cyc = add_cyclic_point(panel["data"], coord=lon)
        im = ax.pcolormesh(
            lon_cyc,
            lat,
            data,
            transform=ccrs.PlateCarree(),
            cmap=panel["cmap"],
            vmin=panel["vmin"],
            vmax=panel["vmax"],
            shading="auto",
        )
        ax.set_global()
        ax.coastlines(linewidth=0.45, color="0.2")
        gl = ax.gridlines(
            linewidth=0.25,
            color="0.55",
            alpha=0.55,
            linestyle="--",
            draw_labels=False,
        )
        gl.xlocator = plt.FixedLocator(np.arange(-180, 181, 60))
        gl.ylocator = plt.FixedLocator(np.arange(-60, 61, 30))
        ax.text(
            0.02,
            0.96,
            panel["label"],
            transform=ax.transAxes,
            ha="left",
            va="top",
            fontsize=10,
            fontweight="bold",
            bbox={"facecolor": "white", "alpha": 0.78, "edgecolor": "none", "pad": 2.0},
        )
        cbar = fig.colorbar(
            im,
            ax=ax,
            orientation="horizontal",
            fraction=0.055,
            pad=0.035,
            aspect=34,
        )
        cbar.set_label(panel["cbar"])

    out_path = FIGURES / out_name
    fig.savefig(out_path, dpi=250, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


def save_npz(
    year: int,
    lat: np.ndarray,
    lon: np.ndarray,
    fields: dict[str, np.ndarray],
    theta_mrad: float,
    velocity_m_s: float,
    dnu_mhz: float,
    use_rayleigh_doppler: bool,
    target_height_m: float,
) -> None:
    suffix = "_rd" if use_rayleigh_doppler else ""
    out_path = DATA / f"global_6km_doppler_error_{year}_annual{suffix}.npz"
    np.savez_compressed(
        out_path,
        latitude=lat,
        longitude=lon,
        target_height_m=np.array(target_height_m),
        theta_mrad=np.array(theta_mrad),
        velocity_m_s=np.array(velocity_m_s),
        delta_nu_mhz=np.array(dnu_mhz),
        rayleigh_doppler=np.array(use_rayleigh_doppler),
        **fields,
    )
    print(f"Saved {out_path}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Plot global 6 km Doppler diagnostics for H2O DIAL."
    )
    parser.add_argument("--year", type=int, default=2024, help="ERA5 year.")
    parser.add_argument(
        "--grid-deg",
        type=float,
        default=1.0,
        help="ERA5 download grid spacing in degrees.",
    )
    parser.add_argument(
        "--target-height-m",
        type=float,
        default=TARGET_HEIGHT_M,
        help="Target geopotential height in meters.",
    )
    parser.add_argument(
        "--theta-mrad",
        type=float,
        default=DEFAULT_THETA_MRAD,
        help="Spaceborne along-track pointing offset in mrad.",
    )
    parser.add_argument(
        "--velocity-m-s",
        type=float,
        default=DEFAULT_SPACEBORNE_V_M_S,
        help="Spaceborne platform speed in m/s.",
    )
    parser.add_argument(
        "--output",
        default=None,
        help="Output figure filename under figures/.",
    )
    parser.add_argument(
        "--no-rayleigh-doppler",
        dest="rayleigh_doppler",
        action="store_false",
        help="Disable Rayleigh-Doppler broadening for diagnostics.",
    )
    parser.set_defaults(rayleigh_doppler=True)
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    nc_path = era5_pressure_path(args.year, args.grid_deg)
    download_era5_pressure_monthly(nc_path, args.year, args.grid_deg)

    lat, lon, monthly = open_era5_6km_monthly(
        nc_path, args.year, args.target_height_m)
    pressure_pa_m = monthly["pressure_Pa_monthly"]
    temperature_k_m = monthly["temperature_K_monthly"]
    q_m = monthly["specific_humidity_monthly"]
    h2o_ppmv_m = dry_air_h2o_ppmv(q_m)
    epsilon_m, dnu_mhz = compute_epsilon_fraction(
        pressure_pa_m,
        temperature_k_m,
        theta_mrad=args.theta_mrad,
        velocity_m_s=args.velocity_m_s,
        use_rayleigh_doppler=args.rayleigh_doppler,
    )
    abs_error_ppmv_m = np.abs(epsilon_m) * h2o_ppmv_m

    fields = {
        "pressure_hpa": np.nanmean(pressure_pa_m, axis=0) / 100.0,
        "temperature_K": np.nanmean(temperature_k_m, axis=0),
        "specific_humidity_kgkg": np.nanmean(q_m, axis=0),
        "h2o_dry_air_mixing_ratio_ppmv": np.nanmean(h2o_ppmv_m, axis=0),
        "epsilon_N_percent": np.nanmean(epsilon_m, axis=0) * 100.0,
        "abs_h2o_dry_air_mixing_ratio_error_ppmv": np.nanmean(
            abs_error_ppmv_m, axis=0),
    }

    print(
        "Annual 6 km diagnostics: "
        f"pressure={np.nanmin(fields['pressure_hpa']):.1f}-"
        f"{np.nanmax(fields['pressure_hpa']):.1f} hPa; "
        f"T={np.nanmin(fields['temperature_K']):.1f}-"
        f"{np.nanmax(fields['temperature_K']):.1f} K; "
        f"H2O={np.nanmin(fields['h2o_dry_air_mixing_ratio_ppmv']):.2f}-"
        f"{np.nanmax(fields['h2o_dry_air_mixing_ratio_ppmv']):.2f} ppmv; "
        f"abs error={np.nanmin(fields['abs_h2o_dry_air_mixing_ratio_error_ppmv']):.4f}-"
        f"{np.nanmax(fields['abs_h2o_dry_air_mixing_ratio_error_ppmv']):.4f} ppmv"
    )

    save_npz(
        args.year,
        lat,
        lon,
        fields,
        args.theta_mrad,
        args.velocity_m_s,
        dnu_mhz,
        args.rayleigh_doppler,
        args.target_height_m,
    )

    out_name = args.output
    if out_name is None:
        rd_suffix = "_rd" if args.rayleigh_doppler else ""
        out_name = f"global_6km_doppler_error_annual{rd_suffix}.png"
    plot_global_6km(
        lat,
        lon,
        fields["pressure_hpa"],
        fields["temperature_K"],
        fields["h2o_dry_air_mixing_ratio_ppmv"],
        fields["abs_h2o_dry_air_mixing_ratio_error_ppmv"],
        out_name,
    )


if __name__ == "__main__":
    main()
