"""Pre-unblinding verification runner (Plume cross-check + 5,000 null/injection trials).

Strictly BLIND: never loads 2014 IOTC effort data.
"""

from __future__ import annotations

import json
import resource
import sys
import time
from dataclasses import asdict
from pathlib import Path

import numpy as np

from .data_io import load_iotc_longline_effort, load_ocean_wind_fields
from .nulls import run_pre_unblinding_nulls
from .plume import empirical_gdp_drifter_plume, simulate_lagrangian_plume


def peak_rss_gb() -> float:
    # macOS ru_maxrss is in bytes
    rss_bytes = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "linux":
        rss_bytes *= 1024
    return rss_bytes / (1024.0 ** 3)


def main() -> None:
    t0 = time.time()
    fields = load_ocean_wind_fields()

    # Engine 1: Lagrangian plumes across windage grid {0.00, 0.01, 0.02, 0.03}
    windages = [0.00, 0.01, 0.02, 0.03]
    plumes = [
        simulate_lagrangian_plume(fields, windage=w, n_particles=1000, seed=20140308 + i)
        for i, w in enumerate(windages)
    ]
    plume_base = plumes[2]  # windage = 0.02

    # Engine 2: Empirical NOAA GDP drifter trajectories cross-check
    plume_gdp, n_drifters = empirical_gdp_drifter_plume()

    # Compare June (month index 3) centroids & occupancy overlap between Engine 1 & Engine 2
    valid = n_drifters >= 5
    dlat_jun = np.abs(plume_base.centroid_lat[valid, 3] - plume_gdp.centroid_lat[valid, 3])
    dlon_jun = np.abs(plume_base.centroid_lon[valid, 3] - plume_gdp.centroid_lon[valid, 3])
    # Cosine similarity of 4-month occupancy vectors per latitude
    cos_sims = []
    for a in np.flatnonzero(valid):
        v1 = plume_base.occupancy[a].ravel()
        v2 = plume_gdp.occupancy[a].ravel()
        denom = np.linalg.norm(v1) * np.linalg.norm(v2)
        if denom > 0:
            cos_sims.append(float(np.dot(v1, v2) / denom))

    # Load ONLY non-2014 historical years (2005-2013, 2015-2019) for scrambled nulls
    hist_years = [y for y in range(2005, 2020) if y != 2014]
    hist_efforts = load_iotc_longline_effort(years=hist_years)

    summary = run_pre_unblinding_nulls(
        plume_baseline=plume_base,
        plumes_by_windage=plumes,
        fields=fields,
        hist_efforts=hist_efforts,
        n_spatial_perm=2000,
        n_scrambled_hist=2000,
        n_inj_excl=500,
        n_inj_pos=300,
        n_inj_low=200,
        seed=20140057,
    )

    out = {
        "plume_crosscheck": {
            "n_lats_with_ge5_gdp_drifters": int(np.sum(valid)),
            "median_gdp_drifters_per_lat": float(np.median(n_drifters)),
            "min_gdp_drifters_per_lat": int(np.min(n_drifters)),
            "max_gdp_drifters_per_lat": int(np.max(n_drifters)),
            "median_june_centroid_dlat_deg": float(np.nanmedian(dlat_jun)),
            "median_june_centroid_dlon_deg": float(np.nanmedian(dlon_jun)),
            "median_occupancy_cosine_sim": float(np.median(cos_sims)),
        },
        "null_suite": asdict(summary),
        "runtime_sec": round(time.time() - t0, 2),
        "peak_rss_gb": round(peak_rss_gb(), 4),
    }

    out_path = Path(__file__).resolve().parent.parent / "results" / "pre_unblind_nulls.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
