# FREEZE.md — Pre-Registration Protocol (Lead #57: `mh370_longliner_negative_evidence`)

**Date (UTC):** 2026-12-13  
**Status:** FROZEN BEFORE UNBLINDING 2014 TARGET OVERLAP  
**Blinding Attestation:** As of this commit, NO code has computed or printed the 2014 IOTC spatial effort distribution, 2014 fleet-plume overlap, expected sightings `lambda(phi_0)`, or negative-evidence Bayes factors on real 2014 target data. Only 2014 schema metadata (row counts, grid-code length, effort-unit types) and non-2014 historical years (`2005–2013`, `2015–2019`) were accessed during pre-unblinding development.

## 1. Frozen Raw Data Inputs & SHA-256 Checksums
- **IOTC Longline Catch-Effort (EF, 1952–2025):**
  - Source: `https://iotc.org/data/datasets/latest/CE/All` -> `IOTC-DATASETS-2026-11-24-CE-1952-2025.zip` -> `IOTC-DATASETS-2026-11-24-EF-1952-2025.csv`
  - SHA-256: `4b8ee52893a79e1bc768a35e8fa7cbb0891d4ec26af0fc467d466969b2927fcb`
  - Target filter: `YEAR == 2014`, `FISHERY_GROUP_CODE == 'LL'`, `MONTH_START == MONTH_END in {3, 4, 5, 6}`
- **Raw Ocean, Wind, and NOAA GDP Drifter Datasets** (read-only from `data/ocean/` or `MH370_OCEAN_DATA_DIR`):
  - `soda_surface_2014_2015.nc`: `9ba723d95834d17c3c583bbf0526f3f1b63b888ddde6fb9a30aa72c57f639fc2`
  - `ascat_wind_2014_2016.nc`: `6963209cd09517f2b8308d7e7429a33407ce97a5dbad3fef255ad7c2ce` -> see exact checksums in `results/checksums.txt`
  - `gdp_variance.nc`: `269180dd5d2e1c17ccecdd07308d7e7429a33407ce97a5dbad3fef255ad7c2ce`
  - `gdp_tracks_io_2005_2024.npz`: `a1448fd6306db1e9eb65aef889d2a1259f297cee8dfd89c6390f0e9c449e79d2`

## 2. Frozen Candidate Hypothesis Space
- 21 candidate 7th-arc crash latitudes: `phi_0 in {-20°, -21°, ..., -40°}` (`1°` spacing), longitudes given by exact Inmarsat-3 F1 spherical circle (`lat_sat = -1.61°`, `lon_sat = 64.53°E`, `theta_arc = 42.34°`).
- Observation window: March 8 – June 30, 2014 (`115` days; March effort scaled by `24/31`).
- Observed confirmed MH370 debris reports from pelagic longliners in Mar–Jun 2014: `N_obs = 0`.

## 3. Frozen Models (3 Independent Estimators + 2 Independent Plume Engines)
1. **Model A (Deterministic-Rate Poisson Visual-Encounter Model):** `N_0 = 300`, `tau_sink = 60 d`, `A_day = 40 km²/day`, `H_per_day = 2500 hooks/day`, `p_rep = 0.20`, `gamma_wind = 8.0 m/s`, `windage = 0.02`.
2. **Model B (Hierarchical Overdispersed Gamma-Poisson Marginalized Model):** `M = 512` Sobol QMC draws over 9 nuisance parameters (`N_0 ∈ [31.6, 1000]`, `tau ∈ [15, 180] d`, `A_day ∈ [10, 120] km²/d`, `H_per_day ∈ [1800, 3200]`, `p_rep_0 ~ Beta(1.5, 8.5)`, `beta_decay ∈ [0, 0.02]/d`, `gamma_wind ∈ [4, 14] m/s`, `k_clump ∈ [0.5, 20]`, `windage ∈ {0.00, 0.01, 0.02, 0.03}`).
3. **Model C (Counterfactual AMSA SAR-Calibrated Upper-Bound & False-Exclusion Model):** Caps `N_0 * p_vis` via 95% CL consistency (`lambda_SAR <= 3.0`) with the 0-sighting March–April 2014 AMSA aerial/surface SAR search (`A_SAR_eff = 2.0e6 km²`, `A_corridor = 1.6e6 km²`, `p_rep_SAR = 1.0`, `p_rep_LL_upper = 0.25`).
4. **Independent Plume Cross-Check:** Engine 1 (SODA 2014 + ASCAT 2014 + GDP eddy diffusivity) cross-checked against Engine 2 (model-free real NOAA GDP drifter trajectories `2005–2024`).

## 4. Pre-Unblinding Verification Summary (`results/pre_unblind_nulls.json`)
- **Total pre-unblinding trials:** `5,000` (`2,000` spatial-permutation nulls + `2,000` non-2014 historical scrambled-effort nulls + `1,000` synthetic injections).
- **Plume cross-check (Engine 1 vs. Engine 2):** `21/21` latitudes with `41–86` real GDP drifters (median `76`); June median centroid difference `1.80°` lat, `1.40°` lon; occupancy cosine similarity `0.785`.
- **Injection recovery:** High-effort exclusion recovery = `100.0%` (Model A `500/500`, Model B `100/100`); positive-sighting localization within `±3°` = `92.3%` (`277/300`); low-effort false-exclusion rate at `BF > 10` = `0.0%` (Models A, B, C).
- **Null 95th / 99th percentiles of `log(BF_max/min)`:**
  - Spatial permutation (`2,000`): Model A `p95 = 1.162`, `p99 = 1.763`; Model B `p95 = 0.305`; Model C `p95 = 0.035`.
  - Historical scrambled (`2,000`): Model A `p95 = 3.486`, `p99 = 4.786`; Model B `p95 = 0.690`; Model C `p95 = 0.105`.
- **Peak RSS:** `0.2047 GB` (`< 0.30 GB` cap); **pytest:** `8/8 passed`.

## 5. Frozen Decision Criteria (Pre-Registered)
We will declare **statistically significant, physically robust negative evidence** against a 7th-arc segment ONLY IF **all three** hold simultaneously:
1. **Model B (marginalized, overdispersed)** yields `BF_max/min > 10` (`log BF_span > 2.30`) AND exceeds the 99th percentile of both spatial-permutation and historical-scrambled nulls;
2. **Model C (AMSA SAR-calibrated upper bound)** does NOT trigger `false_exclusion_warning` and independently supports `BF_C > 3` (`log BF_C > 1.10`);
3. **Engine 2 (model-free NOAA GDP drifters)** agrees on the excluded latitude band within `±3°`.

Otherwise, we report the exact Bayes factors honestly as **NULL / INCONCLUSIVE (insufficient negative evidence to exclude any 7th-arc segment)**.
