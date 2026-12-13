"""Exact spherical geometry for the MH370 7th Arc (00:19:29 UTC, 8 Mar 2014).

Based on Inmarsat-3 F1 sub-satellite point at 00:19:29 UTC
(Ashton et al. 2015, J. Navigation; ATSB 2014/2017):
  lat_sat = -1.61 deg, lon_sat = 64.53 deg E,
  geocentric central angle theta_arc = 42.34 deg (elevation ~38.8 deg).
"""

from __future__ import annotations

import numpy as np

SAT_LAT_DEG = -1.61
SAT_LON_DEG = 64.53
ARC7_CENTRAL_ANGLE_DEG = 42.34
EARTH_RADIUS_KM = 6371.0088


def seventh_arc_lon(lat_deg: np.ndarray | float) -> np.ndarray:
    """Return eastern-branch 7th-arc longitude (deg E) for Southern Hemisphere lat_deg."""
    lat = np.asarray(lat_deg, dtype=np.float64)
    phi = np.deg2rad(lat)
    phi_s = np.deg2rad(SAT_LAT_DEG)
    theta = np.deg2rad(ARC7_CENTRAL_ANGLE_DEG)

    cos_dlon = (np.cos(theta) - np.sin(phi_s) * np.sin(phi)) / (
        np.cos(phi_s) * np.cos(phi)
    )
    if np.any(np.abs(cos_dlon) > 1.0):
        raise ValueError("Latitude outside 7th-arc geometric reach.")
    dlon_deg = np.rad2deg(np.arccos(cos_dlon))
    return SAT_LON_DEG + dlon_deg


def candidate_arc_points(
    lat_min: float = -40.0, lat_max: float = -20.0, step: float = 1.0
) -> tuple[np.ndarray, np.ndarray]:
    """Return (lats, lons) along the 7th arc from lat_max (20S) to lat_min (40S)."""
    n = int(round((lat_max - lat_min) / step)) + 1
    lats = np.linspace(lat_max, lat_min, n)
    lons = seventh_arc_lon(lats)
    return lats, lons


def cell_area_km2(lat_south: float, lat_north: float, dlon_deg: float) -> float:
    """Exact spherical surface area (km^2) of a lat-lon rectangle."""
    phi1 = np.deg2rad(lat_south)
    phi2 = np.deg2rad(lat_north)
    dlon = np.deg2rad(dlon_deg)
    return float((EARTH_RADIUS_KM ** 2) * dlon * abs(np.sin(phi2) - np.sin(phi1)))
