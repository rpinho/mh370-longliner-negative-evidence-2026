"""Three genuinely independent negative-evidence models for MH370 longliner overlap.

Model A: Deterministic-Rate Visual-Encounter Poisson Exposure Model.
Model B: Hierarchical Overdispersed (Gamma-Poisson) Marginalized Reporting & Sea-State Model.
Model C: Counterfactual AMSA SAR-Calibrated Upper-Bound & False-Exclusion Model.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.stats import qmc

from .data_io import EffortGrid, MONTH_DAYS_2014, grid_cell_areas_km2
from .plume import MONTH_WEIGHTS, PlumeResult

# Mid-month elapsed days since March 8, 2014 (Mar 8-31, Apr, May, Jun)
MONTH_MID_DAYS = np.array([12.0, 39.0, 69.5, 100.0], dtype=np.float64)


def sea_state_visibility(wind_speed_ms: np.ndarray, gamma_wind: float = 8.0) -> np.ndarray:
    """Visual detection degradation factor as a function of 10m wind speed (m/s).

    At <= 5 m/s (Beaufort <=3, minimal whitecaps): 1.0.
    Above 5 m/s: exponential decay with e-folding scale gamma_wind (m/s).
    """
    return np.exp(-np.maximum(0.0, wind_speed_ms - 5.0) / gamma_wind)


def _log_bf_vs_uniform(log_like: np.ndarray) -> np.ndarray:
    """Log Bayes factor of each latitude vs uniform average across candidate latitudes."""
    m = float(np.max(log_like))
    log_mean = m + np.log(np.mean(np.exp(log_like - m)))
    return log_like - log_mean


@dataclass
class ModelAResult:
    lats: np.ndarray
    expected_sightings: np.ndarray  # lambda_A(phi_0)
    expected_encounters_pre_report: np.ndarray  # before p_rep
    log_likelihood: np.ndarray  # -lambda_A(phi_0)
    log_bf_vs_uniform: np.ndarray
    bf_max_over_min: float
    monthly_lambda: np.ndarray  # (N_arc, 4)


def run_model_a(
    plume: PlumeResult,
    effort: EffortGrid,
    cell_wind_speed: np.ndarray,
    n_items_0: float = 300.0,
    tau_sink_days: float = 60.0,
    a_day_km2: float = 40.0,
    hooks_per_day: float = 2500.0,
    p_report: float = 0.20,
    gamma_wind: float = 8.0,
    include_trips: bool = True,
) -> ModelAResult:
    """Model A: Visual-encounter Poisson exposure model E[N_sightings(phi_0)]."""
    areas = grid_cell_areas_km2()  # (N_CELLS,)
    v_days = effort.vessel_days(
        hooks_per_day=hooks_per_day, include_trips=include_trips
    )  # (4, N_CELLS)
    # Scale March vessel-days by 24/31 since MH370 disappeared on March 8
    v_days_eff = v_days * MONTH_WEIGHTS[:, None]

    p_vis = sea_state_visibility(cell_wind_speed, gamma_wind=gamma_wind)  # (4, N_CELLS)
    n_surv = n_items_0 * np.exp(-MONTH_MID_DAYS / tau_sink_days)  # (4,)

    # Swept fraction of each cell in each month * visibility
    sweep_vis = (v_days_eff * a_day_km2 / areas[None, :]) * p_vis  # (4, N_CELLS)

    # Expected visual encounters before reporting: (N_arc, 4)
    enc_m = np.einsum("amc,mc->am", plume.occupancy, sweep_vis) * n_surv[None, :]
    lam_m = enc_m * p_report
    lam_tot = np.sum(lam_m, axis=1)
    enc_tot = np.sum(enc_m, axis=1)

    log_like = -lam_tot
    log_bf = _log_bf_vs_uniform(log_like)
    bf_ratio = float(np.exp(np.max(log_like) - np.min(log_like)))

    return ModelAResult(
        lats=plume.lats.copy(),
        expected_sightings=lam_tot,
        expected_encounters_pre_report=enc_tot,
        log_likelihood=log_like,
        log_bf_vs_uniform=log_bf,
        bf_max_over_min=bf_ratio,
        monthly_lambda=lam_m,
    )


@dataclass
class ModelBResult:
    lats: np.ndarray
    marginal_p_zero: np.ndarray  # E_theta[ P(0 | phi_0, theta) ]
    log_marginal_like: np.ndarray
    log_bf_vs_uniform: np.ndarray
    bf_max_over_min: float
    lambda_median: np.ndarray
    lambda_p10: np.ndarray
    lambda_p90: np.ndarray
    n_draws: int


def run_model_b(
    plumes_by_windage: list[PlumeResult],
    effort: EffortGrid,
    cell_wind_speed: np.ndarray,
    n_draws: int = 512,
    seed: int = 20140630,
) -> ModelBResult:
    """Model B: Hierarchical Gamma-Poisson model marginalizing reporting, sea-state,
    debris count, persistence, swath, effort conversion, clumping, and windage.
    """
    from scipy.stats import beta as beta_dist

    areas = grid_cell_areas_km2()
    n_arc = len(plumes_by_windage[0].lats)
    n_w = len(plumes_by_windage)

    # Deterministic Quasi-Monte Carlo (Sobol) over 9 nuisance dimensions
    sampler = qmc.Sobol(d=9, scramble=True, seed=seed)
    m_pow = int(np.ceil(np.log2(n_draws)))
    u = sampler.random_base2(m=m_pow)[:n_draws]  # (n_draws, 9) in (0,1)
    u = np.clip(u, 1e-6, 1.0 - 1e-6)

    n0_draws = 10.0 ** (1.5 + 1.5 * u[:, 0])  # [31.6, 1000] items
    tau_draws = 15.0 * (180.0 / 15.0) ** u[:, 1]  # LogUniform [15, 180] days
    aday_draws = 10.0 * (120.0 / 10.0) ** u[:, 2]  # LogUniform [10, 120] km^2/day
    hpd_draws = 1800.0 + 1400.0 * u[:, 3]  # Uniform [1800, 3200] hooks/day
    prep0_draws = beta_dist.ppf(u[:, 4], 1.5, 8.5)  # Beta(1.5, 8.5), mean 0.15
    bdec_draws = 0.02 * u[:, 5]  # Uniform [0, 0.02] /day attention decay
    gwind_draws = 4.0 + 10.0 * u[:, 6]  # Uniform [4, 14] m/s wind scale
    kclump_draws = 0.5 * (20.0 / 0.5) ** u[:, 7]  # LogUniform [0.5, 20] NegBin k
    widx_draws = np.floor(u[:, 8] * n_w).astype(np.int32)
    widx_draws = np.clip(widx_draws, 0, n_w - 1)

    occ_stack = np.stack([p.occupancy for p in plumes_by_windage], axis=0)  # (n_w, n_arc, 4, C)
    hooks_eff = effort.hooks * MONTH_WEIGHTS[:, None]  # (4, C)
    fdays_eff = effort.fdays * MONTH_WEIGHTS[:, None]
    trips_eff = effort.trips * MONTH_WEIGHTS[:, None]

    lam_samples = np.zeros((n_draws, n_arc), dtype=np.float64)
    pzero_samples = np.zeros((n_draws, n_arc), dtype=np.float64)

    for j in range(n_draws):
        v_eff = hooks_eff / hpd_draws[j] + fdays_eff + trips_eff * 10.0
        p_vis = sea_state_visibility(cell_wind_speed, gamma_wind=gwind_draws[j])
        sweep_vis = (v_eff * aday_draws[j] / areas[None, :]) * p_vis  # (4, C)

        n_surv = n0_draws[j] * np.exp(-MONTH_MID_DAYS / tau_draws[j])
        p_rep_m = prep0_draws[j] * np.exp(-bdec_draws[j] * MONTH_MID_DAYS)

        occ = occ_stack[widx_draws[j]]  # (n_arc, 4, C)
        lam_m = np.einsum("amc,mc->am", occ, sweep_vis) * (n_surv * p_rep_m)[None, :]
        lam_j = np.sum(lam_m, axis=1)
        lam_samples[j] = lam_j

        # Gamma-Poisson (Negative Binomial) zero probability: (1 + lam/k)^(-k)
        k = kclump_draws[j]
        pzero_samples[j] = (1.0 + lam_j / k) ** (-k)

    marg_p0 = np.mean(pzero_samples, axis=0)
    log_marg = np.log(np.maximum(marg_p0, 1e-300))
    log_bf = _log_bf_vs_uniform(log_marg)
    bf_ratio = float(np.exp(np.max(log_marg) - np.min(log_marg)))

    return ModelBResult(
        lats=plumes_by_windage[0].lats.copy(),
        marginal_p_zero=marg_p0,
        log_marginal_like=log_marg,
        log_bf_vs_uniform=log_bf,
        bf_max_over_min=bf_ratio,
        lambda_median=np.median(lam_samples, axis=0),
        lambda_p10=np.percentile(lam_samples, 10, axis=0),
        lambda_p90=np.percentile(lam_samples, 90, axis=0),
        n_draws=n_draws,
    )


@dataclass
class ModelCResult:
    lats: np.ndarray
    sar_calibrated_lambda_upper: np.ndarray  # upper bound on longliner lambda consistent with 0 SAR sightings
    ll_to_sar_effort_ratio: np.ndarray  # effective visual sweep ratio (LL / AMSA SAR)
    log_like_upper_bound: np.ndarray
    log_bf_vs_uniform: np.ndarray
    bf_max_over_min: float
    sar_effective_sweep_km2: float
    implied_sar_lambda_under_model_a: float
    false_exclusion_warning: bool


def run_model_c(
    plume: PlumeResult,
    effort: EffortGrid,
    cell_wind_speed: np.ndarray,
    model_a_res: ModelAResult,
    sar_effective_area_km2: float = 2.0e6,
    sar_lat_band: tuple[float, float] = (-39.0, -28.0),
    sar_corridor_area_km2: float = 1.6e6,
    sar_vis_factor: float = 0.55,
    p_report_ll_upper: float = 0.25,
    a_day_km2: float = 40.0,
    hooks_per_day: float = 2500.0,
    tau_sink_days: float = 60.0,
    gamma_wind: float = 8.0,
) -> ModelCResult:
    """Model C: Counterfactual AMSA March-April 2014 SAR calibration & false-exclusion bound.

    In March 18 - April 28, 2014, dedicated SAR aircraft/ships swept ~4.6M km^2 gross
    (~2.0M km^2 effective net visual search area) across the 28S-39S 7th-arc corridor
    (~1.6M km^2 ocean box) with p_report_SAR = 1.0 and found 0 confirmed MH370 debris.

    Consistency with 0 SAR sightings at 95% CL (P(0 | SAR) >= 0.05 => lambda_SAR <= 3.0)
    directly bounds the maximum effective detectable debris count N_0_eff = N_0 * p_vis_0:
        lambda_SAR = N_0_eff * exp(-t_SAR / tau) * (A_SAR_eff / A_corridor) <= 3.0.
    This yields a model-independent upper bound on longliner expected sightings lambda_C(phi_0).
    """
    areas = grid_cell_areas_km2()
    v_days_eff = effort.vessel_days(hooks_per_day=hooks_per_day) * MONTH_WEIGHTS[:, None]
    p_vis = sea_state_visibility(cell_wind_speed, gamma_wind=gamma_wind)

    # Effective dimensionless swept-area exposure per unit N_0 for each latitude
    surv_factor = np.exp(-MONTH_MID_DAYS / tau_sink_days)
    sweep_vis = (v_days_eff * a_day_km2 / areas[None, :]) * p_vis
    ll_unit_exposure = np.sum(
        np.einsum("amc,mc->am", plume.occupancy, sweep_vis) * surv_factor[None, :],
        axis=1,
    )

    # SAR unit exposure (days 10-51, mean ~30 days, p_report_SAR = 1.0)
    sar_surv = float(np.exp(-30.0 / tau_sink_days))
    sar_unit_exposure = sar_surv * (sar_effective_area_km2 / sar_corridor_area_km2) * sar_vis_factor

    # Under Model A's baseline N_0 = 300, what would SAR have seen?
    implied_sar_lam = 300.0 * sar_unit_exposure

    # Cap N_0 at 95% CL upper bound consistent with 0 SAR sightings (lambda_SAR <= 3.0)
    n0_sar_upper = 3.0 / max(sar_unit_exposure, 1e-9)

    # Longliner upper-bound expected sightings under SAR-consistent N_0
    lam_c_upper = n0_sar_upper * ll_unit_exposure * p_report_ll_upper
    ratio = (ll_unit_exposure * p_report_ll_upper) / max(sar_unit_exposure, 1e-9)

    log_like = -lam_c_upper
    log_bf = _log_bf_vs_uniform(log_like)
    bf_ratio = float(np.exp(np.max(log_like) - np.min(log_like)))

    # Flag false-exclusion risk if Model A implies lambda_SAR > 5 (contradicting 0 SAR sightings)
    # while claiming strong longliner exclusion (BF_A > 10)
    false_excl_warn = bool(implied_sar_lam > 5.0 and model_a_res.bf_max_over_min > 10.0)

    return ModelCResult(
        lats=plume.lats.copy(),
        sar_calibrated_lambda_upper=lam_c_upper,
        ll_to_sar_effort_ratio=ratio,
        log_like_upper_bound=log_like,
        log_bf_vs_uniform=log_bf,
        bf_max_over_min=bf_ratio,
        sar_effective_sweep_km2=sar_effective_area_km2,
        implied_sar_lambda_under_model_a=implied_sar_lam,
        false_exclusion_warning=false_excl_warn,
    )
