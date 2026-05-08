"""Plot global near-surface Doppler-induced DIAL retrieval error.

The figure uses ERA5 single-level monthly means at 1 degree resolution:
2 m temperature, 2 m dewpoint temperature, and surface pressure. The
normalized water-vapor number-density error is evaluated as

    epsilon_N = Delta_sigma0 / Delta_sigmaD - 1

at 2 m/surface pressure conditions for a prescribed spaceborne pointing
offset. The 2 m dewpoint is cached and converted to near-surface H2O number
density for context, but epsilon_N itself depends on the pressure-temperature
dependent absorption cross sections and the Doppler shift.

Default output is an annual-mean Rayleigh-Doppler (RD) version for manuscript
use. A seasonal mode is retained for diagnostics.

Outputs
-------
data/era5_surface_monthly_<year>_1deg.nc
data/global_surface_doppler_error_<year>_annual_rd.npz
figures/global_surface_doppler_error_annual_rd.png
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
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import RegularGridInterpolator

from h2o_lut import bracket_axis, load_h2o_lut

sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).parent.parent
DATA = ROOT / "data"
FIGURES = ROOT / "figures"
DATA.mkdir(exist_ok=True)
FIGURES.mkdir(exist_ok=True)

C_M_PER_S = 2.99792458e8
C_CM_PER_S = 2.99792458e10
K_B = 1.380649e-23

W_ON_CM1 = 12151.8102
W_OFF_CM1 = 12153.976
DEFAULT_SPACEBORNE_V_M_S = 7000.0
DEFAULT_THETA_MRAD = 0.1
RD_WIDE_MHZ = 3500.0
RD_STEP_MHZ = 1.0
R_GAS = 8.314
M_AIR = 0.02897

SEASON_MONTHS = {
    "DJF": ("12", "01", "02"),
    "MAM": ("03", "04", "05"),
    "JJA": ("06", "07", "08"),
    "SON": ("09", "10", "11"),
}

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
    """One-sigma Rayleigh-Doppler spectral width in MHz."""
    nu0_hz = nu0_cm1 * C_CM_PER_S
    return (2.0 * nu0_hz / C_M_PER_S) * np.sqrt(
        R_GAS * temperature_k / M_AIR) / 1e6


def era5_path(year: int, grid_deg: float) -> Path:
    grid_tag = f"{grid_deg:g}".replace(".", "p")
    return DATA / f"era5_surface_monthly_{year}_{grid_tag}deg.nc"


def rd_cache_path(theta_mrad: float, velocity_m_s: float) -> Path:
    theta_tag = f"{theta_mrad:g}".replace(".", "p")
    v_tag = f"{velocity_m_s:g}".replace(".", "p")
    return DATA / f"global_surface_rd_pt_cache_v{v_tag}_theta{theta_tag}.npz"


def download_era5_monthly(target: Path, year: int, grid_deg: float) -> None:
    if target.exists():
        print(f"Found cached ERA5 file: {target}")
        return

    try:
        import cdsapi
    except ImportError as exc:
        raise RuntimeError(
            "cdsapi is not installed. Install it or manually download ERA5 "
            "monthly single-level data from "
            "https://cds.climate.copernicus.eu/datasets/"
            "reanalysis-era5-single-levels-monthly-means"
        ) from exc

    years = [str(year - 1), str(year)]
    request = {
        "product_type": ["monthly_averaged_reanalysis"],
        "variable": [
            "2m_temperature",
            "2m_dewpoint_temperature",
            "surface_pressure",
        ],
        "year": years,
        "month": [f"{m:02d}" for m in range(1, 13)],
        "time": ["00:00"],
        "area": [90, -180, -90, 180],
        "grid": [grid_deg, grid_deg],
        "data_format": "netcdf",
        "download_format": "unarchived",
    }

    print("Downloading ERA5 monthly single-level data via CDS API...")
    print(f"  years: {', '.join(years)}; grid: {grid_deg:g} degree")
    client = cdsapi.Client()
    client.retrieve(
        "reanalysis-era5-single-levels-monthly-means",
        request,
        str(target),
    )
    print(f"Saved {target}")


def time_coord_name(ds: xr.Dataset) -> str:
    for name in ("valid_time", "time"):
        if name in ds.coords:
            return name
    raise KeyError("Could not find ERA5 time coordinate.")


def var_name(ds: xr.Dataset, candidates: tuple[str, ...]) -> str:
    for name in candidates:
        if name in ds:
            return name
    raise KeyError(f"Could not find any variable among {candidates}.")


def season_months(year: int, season: str) -> list[str]:
    if season == "DJF":
        return [f"{year - 1}-12", f"{year}-01", f"{year}-02"]
    return [f"{year}-{month}" for month in SEASON_MONTHS[season]]


def period_months(year: int, mode: str) -> dict[str, list[str]]:
    if mode == "annual":
        return {"Annual": [f"{year}-{month:02d}" for month in range(1, 13)]}
    return {season: season_months(year, season) for season in SEASON_MONTHS}


def open_era5_periods(
    path: Path,
    year: int,
    mode: str,
) -> tuple[np.ndarray, np.ndarray, dict[str, dict[str, np.ndarray]]]:
    read_path = path
    try:
        str(path).encode("ascii")
    except UnicodeEncodeError:
        read_path = Path(tempfile.gettempdir()) / path.name
        if (not read_path.exists()) or read_path.stat().st_size != path.stat().st_size:
            shutil.copy2(path, read_path)
        print(f"Reading ERA5 through temporary ASCII path: {read_path}")

    ds = xr.open_dataset(read_path)
    if "expver" in ds.dims:
        ds = ds.mean("expver", skipna=True)

    t_name = var_name(ds, ("t2m", "2m_temperature"))
    td_name = var_name(ds, ("d2m", "2m_dewpoint_temperature"))
    p_name = var_name(ds, ("sp", "surface_pressure"))
    time_name = time_coord_name(ds)

    lat = ds["latitude"].values
    lon = ds["longitude"].values
    months = ds[time_name].dt.strftime("%Y-%m")

    periods = {}
    for label, wanted in period_months(year, mode).items():
        mask = months.isin(wanted)
        if int(mask.sum()) != len(wanted):
            found = months.where(mask, drop=True).values.tolist()
            raise RuntimeError(
                f"Expected {len(wanted)} monthly fields for {label} {year}, "
                f"found {found}."
            )
        sds = ds.where(mask, drop=True).mean(time_name, skipna=True)
        periods[label] = {
            "temperature_K": sds[t_name].values.astype(np.float64),
            "dewpoint_K": sds[td_name].values.astype(np.float64),
            "pressure_Pa": sds[p_name].values.astype(np.float64),
        }
    ds.close()
    return lat, lon, periods


def saturation_vapor_pressure_pa(td_k: np.ndarray) -> np.ndarray:
    """Bolton-form saturation vapor pressure over water from dewpoint."""
    td_c = td_k - 273.15
    return 611.2 * np.exp(17.67 * td_c / (td_c + 243.5))


def h2o_number_density_m3(td_k: np.ndarray, t_k: np.ndarray) -> np.ndarray:
    e_pa = saturation_vapor_pressure_pa(td_k)
    return e_pa / (K_B * t_k)


def xs_at_wavenumber(
    lut,
    pre_axis: np.ndarray,
    tem_axis: np.ndarray,
    wn_axis: np.ndarray,
    pressure_pa: np.ndarray,
    temperature_k: np.ndarray,
    wn_target: float,
) -> np.ndarray:
    """Evaluate cross section for irregular pressure/temperature point pairs."""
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


def build_or_load_rd_pt_cache(
    lut,
    pre_axis: np.ndarray,
    tem_axis: np.ndarray,
    wn_axis: np.ndarray,
    theta_mrad: float,
    velocity_m_s: float,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Return RD-broadened online P-T fields at zero and shifted offsets."""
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
    print(
        f"  Wavelength center: {W_ON_CM1:.4f} cm^-1; "
        f"wide grid: +/-{RD_WIDE_MHZ:g} MHz at {RD_STEP_MHZ:g} MHz"
    )
    wide_mhz = np.arange(-RD_WIDE_MHZ, RD_WIDE_MHZ + 1e-9, RD_STEP_MHZ)
    wn_wide = W_ON_CM1 + mhz_to_cm1(wide_mhz)
    zero_idx = int(np.argmin(np.abs(wide_mhz)))
    shifted_idx = int(np.argmin(np.abs(wide_mhz - dnu_mhz)))

    n_pre = len(pre_axis)
    n_tem = len(tem_axis)
    xs_on0_rd = np.zeros((n_pre, n_tem), dtype=np.float32)
    xs_onD_rd = np.zeros((n_pre, n_tem), dtype=np.float32)

    for it, temp_k in enumerate(tem_axis):
        sigma_idx = rd_sigma_mhz(W_ON_CM1, float(temp_k)) / RD_STEP_MHZ
        for ip, pressure_pa in enumerate(pre_axis):
            xs_wide = interpolate_spectrum_pair_pt(
                lut, pre_axis, tem_axis, wn_axis,
                float(pressure_pa), float(temp_k), wn_wide)
            xs_rd = gaussian_filter1d(xs_wide, sigma=sigma_idx, mode="nearest")
            xs_on0_rd[ip, it] = xs_rd[zero_idx]
            xs_onD_rd[ip, it] = np.interp(dnu_mhz, wide_mhz, xs_rd)

        if (it + 1) % 25 == 0 or it == 0 or it + 1 == n_tem:
            print(
                f"  temperature {it + 1:3d}/{n_tem}: "
                f"T={temp_k:.1f} K, sigma_RD={sigma_idx * RD_STEP_MHZ:.1f} MHz"
            )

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


def interpolate_spectrum_pair_pt(
    lut,
    pre_axis: np.ndarray,
    tem_axis: np.ndarray,
    wn_axis: np.ndarray,
    p_pa: float,
    t_k: float,
    wn_targets: np.ndarray,
) -> np.ndarray:
    """Local trilinear interpolation for many wavenumbers at one P/T pair."""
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


def compute_global_error(
    periods: dict[str, dict[str, np.ndarray]],
    theta_mrad: float,
    velocity_m_s: float,
    use_rayleigh_doppler: bool,
) -> tuple[dict[str, np.ndarray], dict[str, np.ndarray], float]:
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
        print("Rayleigh-Doppler broadening: ON for online cross section")
    else:
        xs_on0_rd_pt = None
        xs_onD_rd_pt = None
        print("Rayleigh-Doppler broadening: OFF")

    eps_percent = {}
    h2o_density = {}
    for label, fields in periods.items():
        print(f"Computing {label} surface epsilon_N...")
        p = fields["pressure_Pa"]
        t = fields["temperature_K"]

        if use_rayleigh_doppler:
            xs_on0 = xs_from_pt_field(xs_on0_rd_pt, pre, tem, p, t)
            xs_on_d = xs_from_pt_field(xs_onD_rd_pt, pre, tem, p, t)
        else:
            xs_on0 = xs_at_wavenumber(lut, pre, tem, wn, p, t, W_ON_CM1)
            xs_on_d = xs_at_wavenumber(lut, pre, tem, wn, p, t, W_ON_CM1 + dwn)
        xs_off0 = xs_at_wavenumber(lut, pre, tem, wn, p, t, W_OFF_CM1)
        xs_off_d = xs_at_wavenumber(lut, pre, tem, wn, p, t, W_OFF_CM1 + dwn)

        delta0 = xs_on0 - xs_off0
        delta_d = xs_on_d - xs_off_d
        with np.errstate(divide="ignore", invalid="ignore"):
            eps = np.where(np.abs(delta_d) > 1e-40, delta0 / delta_d - 1.0, np.nan)
        eps_percent[label] = eps * 100.0
        h2o_density[label] = h2o_number_density_m3(fields["dewpoint_K"], t)

        finite = eps_percent[label][np.isfinite(eps_percent[label])]
        print(
            f"  {label}: min={np.nanmin(finite):+.4f}%, "
            f"median={np.nanmedian(finite):+.4f}%, "
            f"max={np.nanmax(finite):+.4f}%"
        )

    return eps_percent, h2o_density, dnu_mhz


def color_limits(eps_percent: dict[str, np.ndarray]) -> tuple[float, float]:
    values = np.concatenate([
        arr[np.isfinite(arr)].ravel()
        for arr in eps_percent.values()
        if np.any(np.isfinite(arr))
    ])
    if values.size == 0:
        return -1.0, 1.0
    vmax = float(np.nanmax(np.abs(values)))
    vmax = max(vmax, 0.01)
    vmax = np.ceil(vmax * 100.0) / 100.0
    return 0.0, vmax


def plot_global_map(
    lat: np.ndarray,
    lon: np.ndarray,
    eps_percent: dict[str, np.ndarray],
    theta_mrad: float,
    velocity_m_s: float,
    dnu_mhz: float,
    out_name: str,
) -> None:
    vmin, vmax = color_limits(eps_percent)
    cmap = plt.get_cmap("YlOrRd")

    n_panel = len(eps_percent)
    if n_panel == 1:
        fig, ax = plt.subplots(
            1,
            1,
            figsize=(7.6, 4.3),
            subplot_kw={"projection": ccrs.Robinson()},
            constrained_layout=True,
        )
        axes = np.array([ax])
    elif n_panel == 4:
        fig, axes_2d = plt.subplots(
            2,
            2,
            figsize=(10.8, 5.9),
            subplot_kw={"projection": ccrs.Robinson()},
            constrained_layout=True,
        )
        axes = axes_2d.ravel()
    else:
        raise ValueError(f"Unsupported number of panels: {n_panel}")

    panel_prefix = ["(a) ", "(b) ", "(c) ", "(d) "]
    im = None
    for i, (ax, (label, arr)) in enumerate(zip(axes, eps_percent.items())):
        data, lon_cyc = add_cyclic_point(np.abs(arr), coord=lon)
        im = ax.pcolormesh(
            lon_cyc,
            lat,
            data,
            transform=ccrs.PlateCarree(),
            cmap=cmap,
            vmin=vmin,
            vmax=vmax,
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
        if n_panel > 1:
            ax.text(
                0.02,
                0.96,
                f"{panel_prefix[i]}{label}",
                transform=ax.transAxes,
                ha="left",
                va="top",
                fontsize=10,
                fontweight="bold",
                bbox={
                    "facecolor": "white",
                    "alpha": 0.78,
                    "edgecolor": "none",
                    "pad": 2.0,
                },
            )

    cbar = fig.colorbar(
        im,
        ax=axes.tolist(),
        orientation="horizontal",
        fraction=0.055,
        pad=0.035,
        aspect=42 if n_panel > 1 else 36,
    )
    cbar.set_label(r"Near-surface retrieval error $|\varepsilon_N|$ (%)")
    out_path = FIGURES / out_name
    fig.savefig(out_path, dpi=250, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_path}")


def save_npz(
    year: int,
    lat: np.ndarray,
    lon: np.ndarray,
    eps_percent: dict[str, np.ndarray],
    h2o_density: dict[str, np.ndarray],
    theta_mrad: float,
    velocity_m_s: float,
    dnu_mhz: float,
    use_rayleigh_doppler: bool,
    mode: str,
) -> None:
    suffix = "_rd" if use_rayleigh_doppler else ""
    out_path = DATA / f"global_surface_doppler_error_{year}_{mode}{suffix}.npz"
    payload = {
        "latitude": lat,
        "longitude": lon,
        "theta_mrad": np.array(theta_mrad),
        "velocity_m_s": np.array(velocity_m_s),
        "delta_nu_mhz": np.array(dnu_mhz),
        "rayleigh_doppler": np.array(use_rayleigh_doppler),
        "mode": np.array(mode),
    }
    for label in eps_percent:
        payload[f"epsilon_N_percent_{label}"] = eps_percent[label]
        payload[f"h2o_number_density_m3_{label}"] = h2o_density[label]
    np.savez(out_path, **payload)
    print(f"Saved {out_path}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Plot global near-surface Doppler error for H2O DIAL."
    )
    parser.add_argument(
        "--year",
        type=int,
        default=2024,
        help="ERA5 year. Annual mode uses Jan-Dec of this year.",
    )
    parser.add_argument(
        "--mode",
        choices=("annual", "seasonal"),
        default="annual",
        help="Temporal averaging mode. Default is annual for manuscript use.",
    )
    parser.add_argument(
        "--grid-deg",
        type=float,
        default=1.0,
        help="ERA5 download grid spacing in degrees.",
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
    nc_path = era5_path(args.year, args.grid_deg)
    download_era5_monthly(nc_path, args.year, args.grid_deg)

    lat, lon, periods = open_era5_periods(nc_path, args.year, args.mode)
    eps_percent, h2o_density, dnu_mhz = compute_global_error(
        periods,
        theta_mrad=args.theta_mrad,
        velocity_m_s=args.velocity_m_s,
        use_rayleigh_doppler=args.rayleigh_doppler,
    )
    save_npz(
        args.year,
        lat,
        lon,
        eps_percent,
        h2o_density,
        args.theta_mrad,
        args.velocity_m_s,
        dnu_mhz,
        args.rayleigh_doppler,
        args.mode,
    )
    out_name = args.output
    if out_name is None:
        rd_suffix = "_rd" if args.rayleigh_doppler else ""
        out_name = f"global_surface_doppler_error_{args.mode}{rd_suffix}.png"
    plot_global_map(
        lat,
        lon,
        eps_percent,
        theta_mrad=args.theta_mrad,
        velocity_m_s=args.velocity_m_s,
        dnu_mhz=dnu_mhz,
        out_name=out_name,
    )


if __name__ == "__main__":
    main()
