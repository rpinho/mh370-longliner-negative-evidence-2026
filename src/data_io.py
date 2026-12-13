"""Data loaders for IOTC CWP catch-effort (EF) and raw NOAA/SODA/ASCAT ocean data."""

from __future__ import annotations

import csv
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import netCDF4 as nc
import numpy as np

from .arc import cell_area_km2

# Canonical 5x5 degree Southeast/Southern Indian Ocean grid:
# Latitudes: -50 to 0 in 5-deg steps (10 bands: [-50,-45), ..., [-5,0))
# Longitudes: 20 to 125 in 5-deg steps (21 bands: [20,25), ..., [120,125))
GRID_LAT_EDGES = np.arange(-50.0, 0.1, 5.0)  # len 11 -> 10 bins
GRID_LON_EDGES = np.arange(20.0, 125.1, 5.0)  # len 22 -> 21 bins
N_LAT = len(GRID_LAT_EDGES) - 1  # 10
N_LON = len(GRID_LON_EDGES) - 1  # 21
N_CELLS = N_LAT * N_LON  # 210
TARGET_MONTHS = (3, 4, 5, 6)  # March, April, May, June 2014
MONTH_DAYS_2014 = {3: 24.0, 4: 30.0, 5: 31.0, 6: 30.0}  # Mar 8-31 = 24 days

DEFAULT_RAW_OCEAN_DIR = Path(
    os.environ.get(
        "MH370_OCEAN_DATA_DIR",
        str(Path(__file__).resolve().parent.parent / "data" / "ocean"),
    )
)
DEFAULT_IOTC_EF_CSV = (
    Path(__file__).resolve().parent.parent
    / "data"
    / "IOTC-DATASETS-2026-11-24-EF-1952-2025.csv"
)


@dataclass(frozen=True)
class CWPBox:
    grid_deg: float
    lat_south: float
    lat_north: float
    lon_west: float
    lon_east: float

    @property
    def lat_center(self) -> float:
        return 0.5 * (self.lat_south + self.lat_north)

    @property
    def lon_center(self) -> float:
        return 0.5 * (self.lon_west + self.lon_east)


def decode_cwp_grid(code: str) -> CWPBox:
    """Decode a 7-digit FAO/IOTC CWP grid code (G Q YY XXX) into a lat/lon box.

    G: 5 -> 1x1 deg, 6 -> 5x5 deg, 1 -> 5x10 deg (unsupported here).
    Q: 1 -> NE, 2 -> SE, 3 -> SW, 4 -> NW.
    YY, XXX: corner closest to (0, 0).
    """
    s = code.strip()
    if len(s) != 7 or not s.isdigit():
        raise ValueError(f"Invalid 7-digit CWP grid code: {code!r}")
    g = int(s[0])
    q = int(s[1])
    yy = float(int(s[2:4]))
    xxx = float(int(s[4:7]))

    if g == 5:
        d = 1.0
    elif g == 6:
        d = 5.0
    else:
        raise ValueError(f"Unsupported CWP grid size digit {g} in {code!r}")

    if q == 1:  # NE
        lat_s, lat_n = yy, yy + d
        lon_w, lon_e = xxx, xxx + d
    elif q == 2:  # SE
        lat_s, lat_n = -(yy + d), -yy
        lon_w, lon_e = xxx, xxx + d
    elif q == 3:  # SW
        lat_s, lat_n = -(yy + d), -yy
        lon_w, lon_e = -(xxx + d), -xxx
    elif q == 4:  # NW
        lat_s, lat_n = yy, yy + d
        lon_w, lon_e = -(xxx + d), -xxx
    else:
        raise ValueError(f"Invalid CWP quadrant {q} in {code!r}")

    return CWPBox(d, lat_s, lat_n, lon_w, lon_e)


def latlon_to_cell_index(lat: float, lon: float) -> int | None:
    """Map (lat, lon) to canonical 5x5 cell index in [0, N_CELLS), or None if out of bounds."""
    if not (-50.0 <= lat < 0.0 and 20.0 <= lon < 125.0):
        return None
    ilat = int(np.floor((lat - (-50.0)) / 5.0))
    ilon = int(np.floor((lon - 20.0) / 5.0))
    if 0 <= ilat < N_LAT and 0 <= ilon < N_LON:
        return ilat * N_LON + ilon
    return None


def grid_cell_areas_km2() -> np.ndarray:
    """Return array of shape (N_CELLS,) with exact spherical areas (km^2)."""
    areas = np.zeros(N_CELLS, dtype=np.float64)
    for ilat in range(N_LAT):
        lat_s = float(GRID_LAT_EDGES[ilat])
        lat_n = float(GRID_LAT_EDGES[ilat + 1])
        a = cell_area_km2(lat_s, lat_n, 5.0)
        for ilon in range(N_LON):
            areas[ilat * N_LON + ilon] = a
    return areas


def grid_cell_centers() -> tuple[np.ndarray, np.ndarray]:
    """Return (lat_centers, lon_centers) each of shape (N_CELLS,)."""
    lats = np.zeros(N_CELLS, dtype=np.float64)
    lons = np.zeros(N_CELLS, dtype=np.float64)
    for ilat in range(N_LAT):
        lc = 0.5 * (GRID_LAT_EDGES[ilat] + GRID_LAT_EDGES[ilat + 1])
        for ilon in range(N_LON):
            idx = ilat * N_LON + ilon
            lats[idx] = lc
            lons[idx] = 0.5 * (GRID_LON_EDGES[ilon] + GRID_LON_EDGES[ilon + 1])
    return lats, lons


@dataclass
class EffortGrid:
    """Monthly 5x5 longline effort decomposed by raw unit type (hooks, fdays, trips)."""

    year: int
    months: tuple[int, ...]
    hooks: np.ndarray  # shape (len(months), N_CELLS)
    fdays: np.ndarray  # shape (len(months), N_CELLS)
    trips: np.ndarray  # shape (len(months), N_CELLS)
    n_rows_used: int

    def vessel_days(
        self,
        hooks_per_day: float = 2500.0,
        days_per_trip: float = 10.0,
        include_trips: bool = True,
    ) -> np.ndarray:
        """Convert effort to standardized vessel-days of shape (len(months), N_CELLS)."""
        v = self.hooks / hooks_per_day + self.fdays
        if include_trips:
            v = v + self.trips * days_per_trip
        return v


def load_iotc_longline_effort(
    csv_path: Path | str = DEFAULT_IOTC_EF_CSV,
    years: Iterable[int] = (2014,),
    months: tuple[int, ...] = TARGET_MONTHS,
    exclude_fleets: Iterable[str] = (),
) -> dict[int, EffortGrid]:
    """Load IOTC pelagic longline (FISHERY_GROUP_CODE=='LL') effort onto canonical 5x5 grid."""
    year_set = set(years)
    month_map = {m: i for i, m in enumerate(months)}
    excl = set(exclude_fleets)

    hooks = {y: np.zeros((len(months), N_CELLS), dtype=np.float64) for y in year_set}
    fdays = {y: np.zeros((len(months), N_CELLS), dtype=np.float64) for y in year_set}
    trips = {y: np.zeros((len(months), N_CELLS), dtype=np.float64) for y in year_set}
    counts = {y: 0 for y in year_set}

    with open(csv_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        for row in reader:
            y = int(row["YEAR"])
            if y not in year_set:
                continue
            if row["FISHERY_GROUP_CODE"] != "LL":
                continue
            if row["FLEET_CODE"] in excl:
                continue
            ms = int(row["MONTH_START"])
            me = int(row["MONTH_END"])
            if ms != me or ms not in month_map:
                continue
            val = float(row["EFFORT"])
            if val <= 0.0:
                continue
            code = row["FISHING_GROUND_CODE"].strip()
            if len(code) != 7 or not code.isdigit() or code[0] not in ("5", "6"):
                continue
            box = decode_cwp_grid(code)
            idx = latlon_to_cell_index(box.lat_center, box.lon_center)
            if idx is None:
                continue
            mi = month_map[ms]
            unit = row["EFFORT_UNIT_CODE"]
            if unit == "HOOKS":
                hooks[y][mi, idx] += val
            elif unit == "FDAYS":
                fdays[y][mi, idx] += val
            elif unit == "TRIPS":
                trips[y][mi, idx] += val
            else:
                continue
            counts[y] += 1

    return {
        y: EffortGrid(
            year=y,
            months=months,
            hooks=hooks[y],
            fdays=fdays[y],
            trips=trips[y],
            n_rows_used=counts[y],
        )
        for y in sorted(year_set)
    }


@dataclass
class OceanWindFields:
    """SODA 2014 currents, ASCAT 2014 winds, and GDP eddy variance for Mar-Jun 2014."""

    soda_lat: np.ndarray
    soda_lon: np.ndarray
    soda_u: np.ndarray  # (4, nlat, nlon) m/s for Mar, Apr, May, Jun 2014
    soda_v: np.ndarray
    ascat_lat: np.ndarray
    ascat_lon: np.ndarray
    ascat_u: np.ndarray  # (4, nlat, nlon) m/s
    ascat_v: np.ndarray
    gdp_lat: np.ndarray
    gdp_lon: np.ndarray
    gdp_up2: np.ndarray  # (nlat, nlon) m^2/s^2
    gdp_vp2: np.ndarray
    cell_wind_speed: np.ndarray  # (4, N_CELLS) mean 10m wind speed (m/s)
    ocean_mask: np.ndarray  # (N_CELLS,) bool: True if cell has valid SODA ocean data


def load_ocean_wind_fields(
    raw_dir: Path | str = DEFAULT_RAW_OCEAN_DIR,
) -> OceanWindFields:
    """Load Mar-Jun 2014 SODA surface currents, ASCAT 10m winds, and GDP variance."""
    raw_dir = Path(raw_dir)

    with nc.Dataset(raw_dir / "soda_surface_2014_2015.nc") as ds:
        soda_lat = np.asarray(ds.variables["latitude"][:], dtype=np.float64)
        soda_lon = np.asarray(ds.variables["longitude"][:], dtype=np.float64)
        # First 4 time steps are 2014-03-16, 04-16, 05-16, 06-16
        u_raw = np.ma.filled(ds.variables["u"][0:4, 0, :, :], np.nan).astype(np.float64)
        v_raw = np.ma.filled(ds.variables["v"][0:4, 0, :, :], np.nan).astype(np.float64)

    with nc.Dataset(raw_dir / "ascat_wind_2014_2016.nc") as ds:
        ascat_lat = np.asarray(ds.variables["latitude"][:], dtype=np.float64)
        ascat_lon = np.asarray(ds.variables["longitude"][:], dtype=np.float64)
        wu_raw = np.ma.filled(ds.variables["x_wind"][0:4, 0, :, :], np.nan).astype(
            np.float64
        )
        wv_raw = np.ma.filled(ds.variables["y_wind"][0:4, 0, :, :], np.nan).astype(
            np.float64
        )

    with nc.Dataset(raw_dir / "gdp_variance.nc") as ds:
        gdp_lat = np.asarray(ds.variables["latitude"][:], dtype=np.float64)
        gdp_lon = np.asarray(ds.variables["longitude"][:], dtype=np.float64)
        up2 = np.ma.filled(ds.variables["Up2bar"][:], np.nan).astype(np.float64)
        vp2 = np.ma.filled(ds.variables["Vp2bar"][:], np.nan).astype(np.float64)
        # GDP variance NetCDF may have (lon, lat) or (lat, lon); align to (lat, lon)
        if up2.shape == (len(gdp_lon), len(gdp_lat)):
            up2 = up2.T
            vp2 = vp2.T

    # Compute 5x5 cell mean wind speed and ocean mask
    wspd = np.hypot(wu_raw, wv_raw)
    cell_wind = np.full((4, N_CELLS), 8.0, dtype=np.float64)
    ocean_mask = np.zeros(N_CELLS, dtype=bool)

    for ilat in range(N_LAT):
        ls, ln = GRID_LAT_EDGES[ilat], GRID_LAT_EDGES[ilat + 1]
        sm_lat = (soda_lat >= ls) & (soda_lat < ln)
        am_lat = (ascat_lat >= ls) & (ascat_lat < ln)
        for ilon in range(N_LON):
            lw, le = GRID_LON_EDGES[ilon], GRID_LON_EDGES[ilon + 1]
            idx = ilat * N_LON + ilon
            sm_lon = (soda_lon >= lw) & (soda_lon < le)
            am_lon = (ascat_lon >= lw) & (ascat_lon < le)
            sub_u = u_raw[0][np.ix_(sm_lat, sm_lon)]
            if sub_u.size > 0 and np.mean(np.isfinite(sub_u)) > 0.25:
                ocean_mask[idx] = True
            for mi in range(4):
                sub_w = wspd[mi][np.ix_(am_lat, am_lon)]
                valid = sub_w[np.isfinite(sub_w)]
                if valid.size > 0:
                    cell_wind[mi, idx] = float(np.mean(valid))

    return OceanWindFields(
        soda_lat=soda_lat,
        soda_lon=soda_lon,
        soda_u=u_raw,
        soda_v=v_raw,
        ascat_lat=ascat_lat,
        ascat_lon=ascat_lon,
        ascat_u=wu_raw,
        ascat_v=wv_raw,
        gdp_lat=gdp_lat,
        gdp_lon=gdp_lon,
        gdp_up2=up2,
        gdp_vp2=vp2,
        cell_wind_speed=cell_wind,
        ocean_mask=ocean_mask,
    )
