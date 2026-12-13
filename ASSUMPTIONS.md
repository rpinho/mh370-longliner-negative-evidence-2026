# ASSUMPTIONS.md — MH370 Pelagic Longliner Negative Evidence (Lead #57)

Every implicit physical, statistical, and data assumption is listed below with either a mathematical/numerical verification or a concrete counterexample.

## 1. 7th-Arc Spherical Geometry (`src/arc.py`)
- **Assumption:** At 00:19:29 UTC on 8 March 2014, the locus of candidate impact points lies on a geocentric circle of radius `theta_arc = 42.34°` centered on Inmarsat-3 F1 (`lat = -1.61°`, `lon = 64.53°E`), and impact occurred within `±0.25°` of the 7th arc.
- **Verification:** Verified in `tests/test_pipeline.py::test_seventh_arc_waypoints` against ATSB (2014/2017) reference coordinates (`20°S → 103.5°E`, `30°S → 97.6°E`, `34.5°S → 93.7°E`, `38°S → 88.2°E`; all within `<0.6°`, which is `<12%` of one `5°×5°` IOTC grid cell).
- **Counterexample / Failure Mode:** A prolonged unpowered glide of `~100–200 km` (`1–2°`) past the 7th arc would shift the release point east/west by `~1–2°`. Because IOTC effort is aggregated on `5°×5°` (`~555 km`) boxes and debris disperses `~200–600 km` over Mar–Jun, a `1°` release shift is sub-grid, though it can affect cells right on a 5° meridian boundary.

## 2. IOTC Effort Completeness & CWP Grid Decoding (`src/data_io.py`)
- **Assumption:** IOTC `CE` longline (`FISHERY_GROUP_CODE == 'LL'`) effort in `IOTC-DATASETS-2026-11-24-EF-1952-2025.csv` captures the dominant commercial pelagic longline presence in the Southeast Indian Ocean during March–June 2014, and 7-digit CWP codes (`51/52/61/62`) decode uniquely to 1°×1° and 5°×5° boxes.
- **Verification:** Pre-unblinding schema audit verified all `3,113` 2014 `LL` rows have 7-digit codes (`51/52/61/62`) and single-month strata (`MONTH_START == MONTH_END`); CWP decoding is verified in `tests/test_pipeline.py::test_cwp_grid_decoding`.
- **Counterexample / Failure Mode:** (a) IUU (illegal, unreported, unregulated) vessels and non-reporting distant-water fleets are absent from IOTC `CE` logs (underestimating true vessel-days by an estimated `~10–30%`); (b) IOTC confidentiality rules (Resolution 12/02) can suppress or aggregate cells with `<3` vessels; (c) `5°×5°` aggregation assumes uniform spatial effort within each `~267,000 km²` cell, whereas longliners target specific thermal fronts/seamounts.

## 3. Hooks-to-Vessel-Days Conversion & Visual Swath (`src/models.py`)
- **Assumption:** Industrial pelagic tuna longliners deploy `H_per_day = 2,500` hooks per vessel-day (Model A baseline) and sweep an effective daylight visual area `A_day = L_day × W_vis = 80 km × 0.5 km = 40 km²/vessel-day` for `≥0.5 m` floating debris.
- **Verification:** Model B marginalizes over `H_per_day ~ Uniform(1800, 3200)` and `A_day ~ LogUniform(10, 120) km²/day`.
- **Counterexample / Failure Mode:** Setting occurs largely at night/dawn (zero visual detection), and hauling occurs along the same `~50–80 km` mainline track where crew attention is focused on the branchlines within `<50 m` of the hull, not scanning `±250 m` to the horizon. If effective visual swath is `0.05–0.15 km` (`A_day ≈ 4–12 km²/day`), Model A overestimates encounter rates by `3–10×`.

## 4. Well-Mixed Poisson Encounters vs. Spatial Clumping (Model A vs. Model B)
- **Assumption (Model A):** Debris items and fishing vessels encounter each other as independent Poisson processes within each `5°×5°` cell, giving `P(0) = exp(-lambda)`.
- **Counterexample (Proven in `tests/test_pipeline.py::test_model_b_overdispersion_heavier_tail_than_poisson`):** Real floating debris concentrates in Langmuir windrows and mesoscale convergence filaments (sub-grid scale `1–20 km`). If `N_0` pieces are clumped into a single patch of area `A_patch << A_cell`, a vessel either misses the entire patch or hits multiple pieces at once. Model B explicitly replaces `exp(-lambda)` with the Gamma-Poisson (Negative Binomial) survival probability `(1 + lambda/k)^{-k}` with `k ~ LogUniform(0.5, 20)`. By Jensen's inequality, `E[(1 + lambda/k)^{-k}] > exp(-E[lambda])` strictly for all `lambda > 0`.

## 5. Reporting Probability Given Visual Sighting (`p_report`)
- **Assumption (Model A):** A pelagic longliner crew spotting a floating aircraft panel in March–June 2014 recognizes it as potential MH370 debris and reports it with probability `p_rep = 0.20`.
- **Counterexample / Failure Mode:** Open-ocean longline crews routinely encounter white plastic drums, foam buoys, and FAD debris; isolated `~1 m` honeycomb panels are indistinguishable from marine litter at `100–300 m` without hauling aboard, and distant-water vessels stay at sea for months with limited satellite comms and language barriers. Model B marginalizes `p_rep_0 ~ Beta(1.5, 8.5)` (90% CI `[0.02, 0.36]`) with post-March attention decay `exp(-beta * t)`.

## 6. Plume Transport Accuracy (Engine 1 vs. Engine 2)
- **Assumption:** Monthly SODA 2014 surface currents + ASCAT 2014 windage (`0–3%`) + GDP eddy diffusivity accurately represent the March–June 2014 floating debris plume from `20°S–40°S`.
- **Verification (Pre-Unblinding):** Cross-checked directly against `41–86` real NOAA GDP drifters per latitude (median `76` drifters/lat across all 21 latitudes) from `gdp_tracks_io_2005_2024.npz`. After 4 months (June), median centroid difference is `1.80°` latitude and `1.40°` longitude (less than half of one `5°×5°` cell), with median 4-month occupancy cosine similarity `0.785`.
- **Counterexample / Failure Mode:** Monthly-averaged SODA/ASCAT fields smooth out synoptic cyclones (e.g., Tropical Cyclone Gillian in March 2014) and transient mesoscale eddies, which can displace a real debris patch by `~100–300 km` relative to the monthly-mean advection.

## 7. Counterfactual AMSA SAR Calibration (`Model C`)
- **Assumption:** The March 18 – April 28, 2014 dedicated SAR search (`~4.6M km²` gross, `~2.0M km²` effective net search area across `28°S–39°S` with `p_report_SAR = 1.0`) observed `0` confirmed MH370 debris sightings, placing a 95% CL upper bound `lambda_SAR <= 3.0` on surface-visible debris detectability if the crash occurred in `28°S–39°S`.
- **Counterexample / Failure Mode:** If MH370 actually crashed *outside* the AMSA SAR search box (e.g., north of `28°S` where SAR effort was lower or delayed), the SAR zero-sighting bound would be weaker for northern latitudes. We explicitly note this in `GRIEF.md`.
