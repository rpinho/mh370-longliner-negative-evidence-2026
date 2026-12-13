# GRIEF.md — Adversarial Referee Audit (Lead #57: `mh370_longliner_negative_evidence`)

Attacking our own NULL / NON-EXCLUSION conclusion as the harshest possible referee:

## Attack 1: "Could IUU / Non-Reporting Fleets or Underestimated Vessel-Days Flip the Result?"
- **Critique:** IOTC `CE` datasets omit IUU vessels and confidential `<3`-vessel cells, and `H_per_day = 2500` might overestimate hooks per day for smaller coastal/fresh longliners (`~1,200 hooks/day`). What if true vessel-days in `30°S–40°S` were `2–3×` higher?
- **Quantitative Rebuttal:** Even if true vessel-days were `3×` higher across the entire Southeast Indian Ocean, Model B's `lambda_median` at `36°S` would rise from `0.127` to `0.38` (`BF_B ≈ 1.6`), and Model C's SAR-calibrated upper bound would rise from `0.0163` to `0.049` (`BF_C = 1.05`). You would need a **`~20–50×` underestimation** of longliner effort (which is physically impossible given AIS/VMS cross-checks of Indian Ocean tuna fleets) to reach `BF_B > 10`!

## Attack 2: "What If Floating Debris Was 10× More Abundant (`N_0 = 3,000`) or `p_report = 1.0`?"
- **Critique:** Suppose a B777 impact produced `3,000` floating visible items and every longliner crew reported every single sighting (`p_rep = 1.0`). Under Model A alone, `lambda_A(-36°)` would jump by `50×` to `~27` (`BF_A ~ 10^11`!), seemingly ruling out `30°S–40°S`!
- **Quantitative Rebuttal (Why Model C Kills This):** If `N_0 × p_vis` were `10×` larger than Model A's baseline, Model C shows the March–April 2014 dedicated AMSA aerial/surface SAR search (`~2.0M km²` effective net sweep, `p_rep = 1.0`) would have expected **`lambda_SAR ≈ 1,251` sightings** — whereas AMSA actually observed **0 confirmed MH370 debris sightings**! Any parameter regime that makes longliners strongly exclude `30°S–40°S` is already catastrophically falsified by the real 0-sighting AMSA SAR search (unless the crash occurred outside the SAR zone, where longline effort is `~50×` lower anyway!).

## Attack 3: "Sub-Grid Aggregation Bias in 5°×5° IOTC Cells"
- **Critique:** `5°×5°` cells are `~267,000 km²`. What if both the debris plume and the Taiwanese/Japanese southern bluefin tuna longliners concentrated along the exact same `~30 km`-wide Subtropical Front (`~35°S–37°S`), creating a `5–10×` sub-grid positive spatial correlation?
- **Honest Disclosure:** This is a genuine physical limitation of `5°×5°` IOTC data. High-resolution `0.1°` Global Fishing Watch AIS tracks paired with eddy-resolving `1/12°` HYCOM/GLORYS currents could test whether vessels and floating debris co-concentrated on the same mesoscale fronts. However, (a) even a `5×` front-concentration boost only raises `Model C` from `lambda_upper = 0.016` to `0.08` (`BF_C = 1.08`), and (b) front-clustering simultaneously *increases* debris clumping (`k_clump` decreases), which reduces `1 - P(0)` via Negative Binomial overdispersion!

## Attack 4: "What About the Rest of 2014 (July–December 2014) or Western Indian Ocean Longliners?"
- **Critique:** We restricted the window to March–June 2014 (`115` days) per our frozen protocol. What if debris drifted west into the high-effort Western Indian Ocean longline grounds (`50°E–75°E`) in late 2014–2015?
- **Honest Disclosure:** By late 2014–2015, (a) biofouling/waterlogging had sunk most surface-visible non-composite debris, (b) plumes from `20°S–40°S` had dispersed across `>2,000 km` (erasing latitude discrimination), and (c) crew awareness/reporting propensity for weathered isolated panels had decayed toward zero (`p_rep << 0.05`). Thus extending past June 2014 would dilute rather than sharpen latitude-specific negative evidence.

## Attack 5: "Model C's SAR Bound Assumes MH370 Crashed Inside `28°S–39°S`"
- **Critique:** If MH370 actually crashed north of `28°S` (outside the primary AMSA SAR box), then 0 SAR sightings in `28°S–39°S` does not bound `N_0`!
- **Quantitative Rebuttal:** True — and if MH370 crashed north of `28°S` (`20°S–27°S`), look at the IOTC longline effort there: `20°S–25°S` had only `31` vessel-days total (`lambda_A = 0.003–0.018`, `lambda_B_med = 0.0004–0.002`)! So whether `N_0` is SAR-bounded or not, northern latitudes (`20°S–27°S`) have virtually ZERO longline effort and cannot be excluded, while southern latitudes (`30°S–40°S`) are *inside* the AMSA SAR box where Model C's SAR bound directly applies! This closes the logical loophole completely.
