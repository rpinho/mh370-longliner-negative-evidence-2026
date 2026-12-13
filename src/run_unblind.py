"""Frozen unblinding runner for MH370 pelagic longliner negative evidence (Mar-Jun 2014).

Enforces pre-registration gate: refuses to run unless FREEZE.md is tracked and committed in git.
"""

from __future__ import annotations

import json
import resource
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

from .data_io import (
    N_CELLS,
    grid_cell_areas_km2,
    grid_cell_centers,
    load_iotc_longline_effort,
    load_ocean_wind_fields,
)
from .models import run_model_a, run_model_b, run_model_c
from .plume import empirical_gdp_drifter_plume, simulate_lagrangian_plume


def _require_freeze_committed(repo_root: Path) -> str:
    freeze_path = repo_root / "FREEZE.md"
    if not freeze_path.exists():
        raise RuntimeError("BLINDING GATE: FREEZE.md does not exist. Commit FREEZE.md before unblinding.")
    res = subprocess.run(
        ["git", "log", "-n", "1", "--format=%H", "--", "FREEZE.md"],
        cwd=repo_root,
        capture_output=True,
        text=True,
        check=True,
    )
    commit = res.stdout.strip()
    if not commit:
        raise RuntimeError("BLINDING GATE: FREEZE.md is not committed in git. Commit before unblinding.")
    return commit


def peak_rss_gb() -> float:
    rss_bytes = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "linux":
        rss_bytes *= 1024
    return rss_bytes / (1024.0 ** 3)


def main() -> None:
    repo_root = Path(__file__).resolve().parent.parent
    freeze_commit = _require_freeze_committed(repo_root)

    t0 = time.time()
    fields = load_ocean_wind_fields()
    eff_2014 = load_iotc_longline_effort(years=(2014,))[2014]

    # Plume Engine 1 across windage grid {0.00, 0.01, 0.02, 0.03}
    windages = [0.00, 0.01, 0.02, 0.03]
    plumes = [
        simulate_lagrangian_plume(fields, windage=w, n_particles=1000, seed=20140308 + i)
        for i, w in enumerate(windages)
    ]
    plume_base = plumes[2]  # windage = 0.02

    # Plume Engine 2: Empirical NOAA GDP drifter trajectories
    plume_gdp, n_drifters = empirical_gdp_drifter_plume()

    # Run all 3 genuinely independent models on real Mar-Jun 2014 IOTC LL data
    res_a = run_model_a(plume_base, eff_2014, fields.cell_wind_speed)
    res_b = run_model_b(plumes, eff_2014, fields.cell_wind_speed, n_draws=512, seed=20140630)
    res_c = run_model_c(plume_base, eff_2014, fields.cell_wind_speed, res_a)

    # Cross-check Model A using Engine 2 (model-free empirical GDP drifters)
    res_a_gdp = run_model_a(plume_gdp, eff_2014, fields.cell_wind_speed)

    # Sensitivity checks: windage 0.00 vs 0.03, excluding TRIPS, and SEIO effort summary
    res_a_w0 = run_model_a(plumes[0], eff_2014, fields.cell_wind_speed)
    res_a_w3 = run_model_a(plumes[3], eff_2014, fields.cell_wind_speed)
    res_a_notrips = run_model_a(plume_base, eff_2014, fields.cell_wind_speed, include_trips=False)

    # Summarize 2014 SEIO effort (lat in [-45, -15], lon in [70, 120])
    c_lats, c_lons = grid_cell_centers()
    seio = (c_lats >= -45.0) & (c_lats <= -15.0) & (c_lons >= 70.0) & (c_lons <= 120.0)
    v_days = eff_2014.vessel_days()
    seio_hooks = float(np.sum(eff_2014.hooks[:, seio]))
    seio_vdays = float(np.sum(v_days[:, seio]))

    # Latitudinal band summary of 2014 SEIO effort (lon 75-115E)
    band_effort = {}
    for b_lo, b_hi in [(-25, -20), (-30, -25), (-35, -30), (-40, -35), (-45, -40)]:
        m = (c_lats >= b_lo) & (c_lats < b_hi) & (c_lons >= 75.0) & (c_lons <= 115.0)
        band_effort[f"{abs(b_hi)}S-{abs(b_lo)}S"] = {
            "hooks_mar_jun": float(np.sum(eff_2014.hooks[:, m])),
            "vessel_days_mar_jun": float(np.sum(v_days[:, m])),
            "active_cells_mar_jun": int(np.count_nonzero(np.sum(v_days[:, m], axis=0))),
        }

    per_lat = []
    for i, lat in enumerate(res_a.lats):
        per_lat.append(
            {
                "lat_deg": float(lat),
                "lon_arc_deg": float(plume_base.lons[i]),
                "model_a_lambda": round(float(res_a.expected_sightings[i]), 5),
                "model_a_encounters_pre_report": round(float(res_a.expected_encounters_pre_report[i]), 5),
                "model_a_log_bf_vs_uniform": round(float(res_a.log_bf_vs_uniform[i]), 5),
                "model_b_lambda_median": round(float(res_b.lambda_median[i]), 5),
                "model_b_lambda_p90": round(float(res_b.lambda_p90[i]), 5),
                "model_b_p_zero": round(float(res_b.marginal_p_zero[i]), 5),
                "model_b_log_bf_vs_uniform": round(float(res_b.log_bf_vs_uniform[i]), 5),
                "model_c_lambda_upper": round(float(res_c.sar_calibrated_lambda_upper[i]), 5),
                "model_c_ll_to_sar_ratio": round(float(res_c.ll_to_sar_effort_ratio[i]), 6),
                "model_c_log_bf_vs_uniform": round(float(res_c.log_bf_vs_uniform[i]), 5),
                "engine2_gdp_model_a_lambda": round(float(res_a_gdp.expected_sightings[i]), 5),
            }
        )

    out = {
        "freeze_commit": freeze_commit,
        "iotc_2014_summary": {
            "n_rows_mar_jun_ll_in_grid": eff_2014.n_rows_used,
            "seio_total_hooks_mar_jun": seio_hooks,
            "seio_total_vessel_days_mar_jun": round(seio_vdays, 2),
            "band_effort_75E_115E": band_effort,
        },
        "headline": {
            "model_a_bf_max_over_min": round(res_a.bf_max_over_min, 5),
            "model_a_log_bf_span": round(float(np.log(res_a.bf_max_over_min)), 5),
            "model_a_max_lambda": round(float(np.max(res_a.expected_sightings)), 5),
            "model_a_max_lambda_lat": float(res_a.lats[int(np.argmax(res_a.expected_sightings))]),
            "model_a_min_lambda": round(float(np.min(res_a.expected_sightings)), 5),
            "model_a_min_lambda_lat": float(res_a.lats[int(np.argmin(res_a.expected_sightings))]),
            "model_b_bf_max_over_min": round(res_b.bf_max_over_min, 5),
            "model_b_log_bf_span": round(float(np.log(res_b.bf_max_over_min)), 5),
            "model_b_max_lambda_median": round(float(np.max(res_b.lambda_median)), 5),
            "model_c_bf_max_over_min": round(res_c.bf_max_over_min, 5),
            "model_c_log_bf_span": round(float(np.log(res_c.bf_max_over_min)), 5),
            "model_c_max_lambda_upper": round(float(np.max(res_c.sar_calibrated_lambda_upper)), 5),
            "model_c_implied_sar_lambda_under_model_a": round(res_c.implied_sar_lambda_under_model_a, 3),
            "model_c_false_exclusion_warning": res_c.false_exclusion_warning,
            "engine2_gdp_model_a_bf_max_over_min": round(res_a_gdp.bf_max_over_min, 5),
            "engine2_gdp_model_a_max_lambda": round(float(np.max(res_a_gdp.expected_sightings)), 5),
            "sensitivity_w0_bf": round(res_a_w0.bf_max_over_min, 5),
            "sensitivity_w3_bf": round(res_a_w3.bf_max_over_min, 5),
            "sensitivity_notrips_bf": round(res_a_notrips.bf_max_over_min, 5),
        },
        "per_latitude": per_lat,
        "runtime_sec": round(time.time() - t0, 2),
        "peak_rss_gb": round(peak_rss_gb(), 4),
    }

    out_path = repo_root / "results" / "unblinded_results.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(out["headline"], indent=2))
    print(json.dumps(out["iotc_2014_summary"], indent=2))


if __name__ == "__main__":
    main()
