"""Two independent March-June 2014 floating debris plume engines.

Engine 1: Lagrangian particle advection driven by SODA 2014 surface currents,
          ASCAT 2014 10m windage, and NOAA GDP eddy diffusivity (gdp_variance.nc).
Engine 2: Model-free empirical NOAA GDP drifter trajectories (gdp_tracks_io_2005_2024.npz)
          passing near each 7th-arc latitude in Feb-Apr (2005-2024).
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .arc import EARTH_RADIUS_KM, candidate_arc_points
from .data_io import (
    DEFAULT_RAW_OCEAN_DIR,
    GRID_LAT_EDGES,
    GRID_LON_EDGES,
    N_CELLS,
    N_LAT,
    N_LON,
    OceanWindFields,
    TARGET_MONTHS,
)

SECONDS_PER_DAY = 86400.0
KM_PER_DEG_LAT = (np.pi / 180.0) * EARTH_RADIUS_KM  # ~111.195 km/deg
# March 8 to June 30, 2014 = 24 (Mar) + 30 (Apr) + 31 (May) + 30 (Jun) = 115 days
N_SIM_DAYS = 115
DAY_TO_MONTH_IDX = np.array(
    [0] * 24 + [1] * 30 + [2] * 31 + [3] * 30, dtype=np.int32
)  # 0=Mar, 1=Apr, 2=May, 3=Jun
MONTH_WEIGHTS = np.array([24.0 / 31.0, 1.0, 1.0, 1.0], dtype=np.float64)


def _bilinear_interp_2d(
    grid: np.ndarray,
    lat_axis: np.ndarray,
    lon_axis: np.ndarray,
    lat: np.ndarray,
    lon: np.ndarray,
) -> np.ndarray:
    """Fast vectorized bilinear interpolation on a regular (lat, lon) grid with NaN fallback."""
    dlat = lat_axis[1] - lat_axis[0]
    dlon = lon_axis[1] - lon_axis[0]

    fi = (lat - lat_axis[0]) / dlat
    fj = (lon - lon_axis[0]) / dlon

    i0 = np.clip(np.floor(fi).astype(np.int32), 0, len(lat_axis) - 2)
    j0 = np.clip(np.floor(fj).astype(np.int32), 0, len(lon_axis) - 2)
    wi = np.clip(fi - i0, 0.0, 1.0)
    wj = np.clip(fj - j0, 0.0, 1.0)

    v00 = grid[i0, j0]
    v01 = grid[i0, j0 + 1]
    v10 = grid[i0 + 1, j0]
    v11 = grid[i0 + 1, j0 + 1]

    w00 = (1.0 - wi) * (1.0 - wj)
    w01 = (1.0 - wi) * wj
    w10 = wi * (1.0 - wj)
    w11 = wi * wj

    num = np.zeros_like(lat, dtype=np.float64)
    den = np.zeros_like(lat, dtype=np.float64)
    for v, w in ((v00, w00), (v01, w01), (v10, w10), (v11, w11)):
        ok = np.isfinite(v)
        num += np.where(ok, v * w, 0.0)
        den += np.where(ok, w, 0.0)

    return np.where(den > 1e-9, num / np.maximum(den, 1e-9), 0.0)


@dataclass
class PlumeResult:
    """Monthly 5x5 occupancy probabilities P(cell | lat_0, month) for all 7th-arc latitudes."""

    lats: np.ndarray  # (N_arc,)
    lons: np.ndarray  # (N_arc,)
    months: tuple[int, ...]  # (3, 4, 5, 6)
    occupancy: np.ndarray  # (N_arc, 4, N_CELLS), sum_c P <= 1.0 per (lat, month)
    centroid_lat: np.ndarray  # (N_arc, 4)
    centroid_lon: np.ndarray  # (N_arc, 4)
    windage: float
    engine: str


def simulate_lagrangian_plume(
    fields: OceanWindFields,
    windage: float = 0.02,
    n_particles: int = 1000,
    t_lagrangian_days: float = 2.0,
    release_jitter_deg: float = 0.25,
    seed: int = 20140308,
    lat_min: float = -40.0,
    lat_max: float = -20.0,
    lat_step: float = 1.0,
) -> PlumeResult:
    """Engine 1: Advect floating debris particles from 7th arc (Mar 8 - Jun 30, 2014)."""
    lats0, lons0 = candidate_arc_points(lat_min, lat_max, lat_step)
    n_arc = len(lats0)
    rng = np.random.default_rng(seed)

    # Initial particle positions: shape (n_arc, n_particles)
    plat = lats0[:, None] + rng.uniform(
        -release_jitter_deg, release_jitter_deg, size=(n_arc, n_particles)
    )
    plon = lons0[:, None] + rng.uniform(
        -release_jitter_deg, release_jitter_deg, size=(n_arc, n_particles)
    )

    occupancy = np.zeros((n_arc, 4, N_CELLS), dtype=np.float64)
    sum_lat = np.zeros((n_arc, 4), dtype=np.float64)
    sum_lon = np.zeros((n_arc, 4), dtype=np.float64)
    day_counts = np.zeros(4, dtype=np.float64)

    # Precompute diffusivity grids (m^2/s) from GDP velocity variance
    t_l_sec = t_lagrangian_days * SECONDS_PER_DAY
    kx_grid = np.clip(np.nan_to_num(fields.gdp_up2, nan=0.015) * t_l_sec, 200.0, 5000.0)
    ky_grid = np.clip(np.nan_to_num(fields.gdp_vp2, nan=0.015) * t_l_sec, 200.0, 5000.0)

    def vel_deg_per_day(mi: int, la: np.ndarray, lo: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        u_c = _bilinear_interp_2d(fields.soda_u[mi], fields.soda_lat, fields.soda_lon, la, lo)
        v_c = _bilinear_interp_2d(fields.soda_v[mi], fields.soda_lat, fields.soda_lon, la, lo)
        u_w = _bilinear_interp_2d(fields.ascat_u[mi], fields.ascat_lat, fields.ascat_lon, la, lo)
        v_w = _bilinear_interp_2d(fields.ascat_v[mi], fields.ascat_lat, fields.ascat_lon, la, lo)
        u = u_c + windage * u_w  # m/s
        v = v_c + windage * v_w  # m/s
        cos_la = np.maximum(np.cos(np.deg2rad(la)), 0.15)
        dlat_day = (v * SECONDS_PER_DAY / 1000.0) / KM_PER_DEG_LAT
        dlon_day = (u * SECONDS_PER_DAY / 1000.0) / (KM_PER_DEG_LAT * cos_la)
        return dlat_day, dlon_day

    for day in range(N_SIM_DAYS):
        mi = int(DAY_TO_MONTH_IDX[day])
        day_counts[mi] += 1.0

        # Record occupancy in canonical 5x5 grid
        ilat = np.floor((plat - (-50.0)) / 5.0).astype(np.int32)
        ilon = np.floor((plon - 20.0) / 5.0).astype(np.int32)
        in_grid = (ilat >= 0) & (ilat < N_LAT) & (ilon >= 0) & (ilon < N_LON)
        cidx = ilat * N_LON + ilon

        for a in range(n_arc):
            valid_c = cidx[a, in_grid[a]]
            if valid_c.size > 0:
                occupancy[a, mi] += np.bincount(valid_c, minlength=N_CELLS)
        sum_lat[:, mi] += np.mean(plat, axis=1)
        sum_lon[:, mi] += np.mean(plon, axis=1)

        # RK2 midpoint advection step (dt = 1 day)
        dlat1, dlon1 = vel_deg_per_day(mi, plat, plon)
        mid_lat = plat + 0.5 * dlat1
        mid_lon = plon + 0.5 * dlon1
        dlat2, dlon2 = vel_deg_per_day(mi, mid_lat, mid_lon)

        # Stochastic eddy diffusion step
        kx = _bilinear_interp_2d(kx_grid, fields.gdp_lat, fields.gdp_lon, plat, plon)
        ky = _bilinear_interp_2d(ky_grid, fields.gdp_lat, fields.gdp_lon, plat, plon)
        cos_la = np.maximum(np.cos(np.deg2rad(plat)), 0.15)
        sig_lat = (np.sqrt(2.0 * ky * SECONDS_PER_DAY) / 1000.0) / KM_PER_DEG_LAT
        sig_lon = (np.sqrt(2.0 * kx * SECONDS_PER_DAY) / 1000.0) / (KM_PER_DEG_LAT * cos_la)

        plat = plat + dlat2 + sig_lat * rng.standard_normal(plat.shape)
        plon = plon + dlon2 + sig_lon * rng.standard_normal(plon.shape)

        # Keep particles inside domain bounds (prevent numerical escape)
        plat = np.clip(plat, -51.5, 9.5)
        plon = np.clip(plon, 15.0, 124.5)

    for mi in range(4):
        occupancy[:, mi, :] /= n_particles * day_counts[mi]
        sum_lat[:, mi] /= day_counts[mi]
        sum_lon[:, mi] /= day_counts[mi]

    return PlumeResult(
        lats=lats0,
        lons=lons0,
        months=TARGET_MONTHS,
        occupancy=occupancy,
        centroid_lat=sum_lat,
        centroid_lon=sum_lon,
        windage=windage,
        engine="soda2014_ascat2014_gdp_diff",
    )


def empirical_gdp_drifter_plume(
    raw_dir: Path | str = DEFAULT_RAW_OCEAN_DIR,
    capture_radius_deg: float = 2.5,
    lat_min: float = -40.0,
    lat_max: float = -20.0,
    lat_step: float = 1.0,
) -> tuple[PlumeResult, np.ndarray]:
    """Engine 2: Model-free empirical plume from real NOAA GDP drifter trajectories.

    Selects drifters passing within +/-capture_radius_deg of each 7th-arc point
    during Feb-Apr (climatological autumn window matching Mar 2014) and tracks
    their actual 5x5 cell occupancy over days 0-115.

    Returns (PlumeResult, n_drifters_per_lat).
    """
    raw_dir = Path(raw_dir)
    d = np.load(raw_dir / "gdp_tracks_io_2005_2024.npz")
    did = d["drifter_id"]
    tsec = d["time_sec"]
    dlat = d["lat"].astype(np.float64)
    dlon = d["lon"].astype(np.float64)

    # Convert unix timestamp to calendar month (approximate: day of year)
    # Exact calendar month via numpy datetime64[s]
    dt = tsec.astype("datetime64[s]")
    months_arr = (dt.astype("datetime64[M]").astype(np.int64) % 12) + 1
    in_season = (months_arr >= 2) & (months_arr <= 4)

    lats0, lons0 = candidate_arc_points(lat_min, lat_max, lat_step)
    n_arc = len(lats0)
    occupancy = np.zeros((n_arc, 4, N_CELLS), dtype=np.float64)
    cent_lat = np.full((n_arc, 4), np.nan, dtype=np.float64)
    cent_lon = np.full((n_arc, 4), np.nan, dtype=np.float64)
    n_matched = np.zeros(n_arc, dtype=np.int32)

    # Group row slices by drifter_id (array is sorted by drifter_id, time_sec)
    order = np.lexsort((tsec, did))
    did = did[order]
    tsec = tsec[order]
    dlat = dlat[order]
    dlon = dlon[order]
    in_season = in_season[order]

    change = np.flatnonzero(np.diff(did) != 0) + 1
    starts = np.concatenate(([0], change))
    ends = np.concatenate((change, [len(did)]))

    # Day bin edges for Mar (0-24), Apr (24-54), May (54-85), Jun (85-115)
    bin_edges = [(0.0, 24.0), (24.0, 54.0), (54.0, 85.0), (85.0, 115.0)]

    for a in range(n_arc):
        la0, lo0 = lats0[a], lons0[a]
        lat_acc = [[] for _ in range(4)]
        lon_acc = [[] for _ in range(4)]
        occ_counts = np.zeros((4, N_CELLS), dtype=np.float64)
        tot_counts = np.zeros(4, dtype=np.float64)

        for s, e in zip(starts, ends):
            sl_lat = dlat[s:e]
            sl_lon = dlon[s:e]
            sl_sea = in_season[s:e]
            hit = np.flatnonzero(
                sl_sea
                & (np.abs(sl_lat - la0) <= capture_radius_deg)
                & (np.abs(sl_lon - lo0) <= capture_radius_deg)
            )
            if hit.size == 0:
                continue
            i0 = int(hit[0])
            t0 = tsec[s + i0]
            dt_days = (tsec[s + i0 : e] - t0) / SECONDS_PER_DAY
            keep = dt_days <= N_SIM_DAYS
            dt_days = dt_days[keep]
            if dt_days.size < 4:
                continue
            n_matched[a] += 1
            sub_lat = sl_lat[i0 : i0 + dt_days.size]
            sub_lon = sl_lon[i0 : i0 + dt_days.size]

            for mi, (d0, d1) in enumerate(bin_edges):
                m_mask = (dt_days >= d0) & (dt_days < d1)
                if not np.any(m_mask):
                    continue
                mla = sub_lat[m_mask]
                mlo = sub_lon[m_mask]
                lat_acc[mi].append(float(np.mean(mla)))
                lon_acc[mi].append(float(np.mean(mlo)))
                ilat = np.floor((mla - (-50.0)) / 5.0).astype(np.int32)
                ilon = np.floor((mlo - 20.0) / 5.0).astype(np.int32)
                ok = (ilat >= 0) & (ilat < N_LAT) & (ilon >= 0) & (ilon < N_LON)
                if np.any(ok):
                    cidx = ilat[ok] * N_LON + ilon[ok]
                    # Weight each drifter equally in this month
                    w = 1.0 / len(mla)
                    for ci in cidx:
                        occ_counts[mi, ci] += w
                    tot_counts[mi] += 1.0

        for mi in range(4):
            if tot_counts[mi] > 0:
                occupancy[a, mi] = occ_counts[mi] / tot_counts[mi]
                cent_lat[a, mi] = float(np.mean(lat_acc[mi]))
                cent_lon[a, mi] = float(np.mean(lon_acc[mi]))

    return (
        PlumeResult(
            lats=lats0,
            lons=lons0,
            months=TARGET_MONTHS,
            occupancy=occupancy,
            centroid_lat=cent_lat,
            centroid_lon=cent_lon,
            windage=np.nan,
            engine="empirical_noaa_gdp_2005_2024",
        ),
        n_matched,
    )
