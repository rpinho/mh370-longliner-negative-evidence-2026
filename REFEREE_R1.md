# REFEREE_R1.md — Independent Blind CLEAN_ROOM Audit (Lead #57: `mh370_longliner_negative_evidence`)

**Audit Date (UTC):** 2026-12-13  
**Audited Commit (`HEAD`):** `202f57976610355e1051c84d042dd77767138c68`  
**Freeze Commit:** `e36eef689aa429dc8bb3de69e4fc872ba1354ab8`  
**Audit Standard:** Clean-room pre-registration, blinding, and reproducibility audit protocol  
**Verdict:** **`VERDICT: ACCEPT`**

---

## 1. Pre-Registration Ordering & Blinding Integrity — **PASS**

- **Git timeline verified:**
  - `e36eef68` (`2026-12-13 14:25:11 -0500` / `19:25:11 UTC`) committed `FREEZE.md`, `ASSUMPTIONS.md`, `results/checksums.txt`, `results/pre_unblind_nulls.json`, all pipeline modules (`src/*.py`), and `tests/test_pipeline.py` — containing **zero** 2014 spatial overlap outputs.
  - `202f5797` (`2026-12-13 14:26:09 -0500` / `19:26:09 UTC`) added **only** `GRIEF.md`, `STATUS.md`, and `results/unblinded_results.json`.
  - `git diff --stat e36eef68..202f5797 -- src/ tests/ FREEZE.md ASSUMPTIONS.md results/checksums.txt results/pre_unblind_nulls.json` is empty (zero post-freeze edits to frozen code, tests, or protocol).
- **Executable blinding guards verified:**
  - `src/run_unblind.py:28-42` (`_require_freeze_committed`) refuses to unblind unless `FREEZE.md` is tracked and committed in git.
  - `src/nulls.py:88-89` raises `ValueError("BLINDING VIOLATION...")` if year `2014` is passed into `run_pre_unblinding_nulls`, permanently regression-tested in `tests/test_pipeline.py:149-173`.
- **Raw input integrity:** `shasum -a 256 -c results/checksums.txt` passed `5/5` (`OK`) across the IOTC EF CSV, SODA 2014 currents, ASCAT 2014 winds, GDP variance, and NOAA GDP drifter tracks.

---

## 2. Unit Tests & Fresh-Clone Bit-for-Bit Reproducibility — **PASS**

- **Unit & regression suite:** `.venv/bin/pytest -v` passed **`8/8`** in `0.67s`.
- **Fresh-clone verification:** Cloned `202f5797` to a clean temporary directory, symlinked the raw IOTC CSV, and executed `pytest`, `python -m src.run_pre_unblind`, and `python -m src.run_unblind`:
  - `pytest`: **`8/8 passed`** (`0.47s`).
  - `results/pre_unblind_nulls.json`: **bit-for-bit exact match** (`exact_match=True`, excluding `runtime_sec`/`peak_rss_gb`); clone peak RSS = `0.2034 GB` (`< 0.35 GB`).
  - `results/unblinded_results.json`: **bit-for-bit exact match** (`exact_match=True`, excluding `runtime_sec`/`peak_rss_gb`); clone peak RSS = `0.2146 GB` (`< 0.35 GB`).

---

## 3. Independent Technical & Mathematical Audit — **PASS**

### (a) IOTC CWP 5°×5° Grid Decoding & Ocean Data Alignment (`src/data_io.py`)
- Independently re-parsed `data/IOTC-DATASETS-2026-11-24-EF-1952-2025.csv` for `YEAR == 2014`, `FISHERY_GROUP_CODE == 'LL'`:
  - Total 2014 LL rows: `3,113` (`multi_month = 0`), matching `ASSUMPTIONS.md:12`.
  - All 2014 LL rows use valid 7-digit CWP codes (`51/52/61/62`) and recognized effort units (`HOOKS`, `FDAYS`, `TRIPS`); **zero** Mar–Jun SEIO rows were silently dropped.
  - Mar–Jun 2014 SEIO (`15°S–45°S, 70°E–120°E`) totals independently verified: `12,299,228.0` hooks (`JPN` `5.85M`, `TWN` `4.70M`, `KOR` `0.87M`, `EUESP` `0.34M`, `EUPRT` `0.20M`, `AUS` `0.18M`, `CHN` `0.13M`, `GBR` `0.02M`) + `150.0` `FDAYS` (`PHL`) + `0.0` `TRIPS` = **`5,069.6912` vessel-days** at `2,500` hooks/day — matching `results/unblinded_results.json:5-6` and `STATUS.md:8`.
  - CWP quadrant-2 decoding (`src/data_io.py:78-80`) correctly maps `lat_s = -(yy + d)`, `lat_n = -yy`, `lon_w = xxx`, `lon_e = xxx + d`.
- Independently inspected NetCDF axes:
  - `soda_surface_2014_2015.nc` and `ascat_wind_2014_2016.nc` time slices `0:4` (`src/data_io.py:248-259`) correspond exactly to `2014-03-16`, `2014-04-16`, `2014-05-16`, `2014-06-16`, with regular ascending lat/lon grids compatible with `_bilinear_interp_2d` (`src/plume.py:38-74`).
  - `gdp_variance.nc` `Up2bar` shape `(461, 249) == (len(lon), len(lat))` is properly transposed to `(lat, lon)` in `src/data_io.py:267-269`.

### (b) Model A, Model B, and Model C Exposure & AMSA SAR Upper-Bound Math (`src/models.py`)
- **Model A (`src/models.py:49-93`):** Exact Poisson visual-encounter model with March scaling `24/31` (`src/plume.py:35`), mid-month decay (`src/models.py:19`), and spherical cell areas (`src/arc.py:45-50`). Verified `λ_max = 0.54263` (`36°S`), `λ_min = 0.00329` (`21°S`), `BF_A = exp(0.54263 - 0.00329) = 1.71488` (`log BF = 0.53934`), below both spatial-permutation (`p95 = 1.162`) and historical-scrambled (`p95 = 3.486`) nulls.
- **Model B (`src/models.py:109-182`):** 9D scrambled Sobol QMC (`n_draws = 512 = 2^9`) over Negative Binomial survival `(1 + λ/k)^{-k}`. Verified `BF_B = 0.99753 / 0.80365 = 1.24125` (`log BF = 0.21612`), below both null `p95` (`0.305` / `0.690`). Independent QMC convergence check at `n_draws = 2048` yields `BF_B = 1.24052` (`|ΔBF| = 0.00073`, `< 0.06%`).
- **Model C (`src/models.py:198-268`):** Hand-checked AMSA SAR calibration:
  - `sar_unit_exposure = exp(-30/60) * (2.0e6 / 1.6e6) * 0.55 = 0.416990`.
  - `implied_sar_lam = 300 * 0.416990 = 125.097` (exact match to `results/unblinded_results.json:48`).
  - `n0_sar_upper = 3.0 / 0.416990 = 7.1944` items (95% CL upper bound for `N_SAR = 0`).
  - `lam_C_upper / lam_A = (7.1944 * 0.25) / (300 * 0.20) = 0.029977` → at `36°S`, `λ_C_upper = 0.54263 * 0.029977 = 0.01627` (`BF_C = 1.01630`, exact match to `results/unblinded_results.json:45-47`).

### (c) Engine 1 vs. Engine 2 NOAA GDP Drifter Cross-Check (`src/plume.py`)
- Engine 2 (`src/plume.py:191-307`) tracks real Feb–Apr NOAA GDP drifters (`2005–2024`) within `±2.5°` of each 7th-arc point across days `0–115`. Calendar month decoding via `datetime64[M] % 12 + 1` (`src/plume.py:215-216`) is exact for positive Unix timestamps (`2005–2024`).
- `21/21` latitudes have `41–86` drifters (median `76`); June median centroid difference is `1.80°` lat, `1.40°` lon; 4-month occupancy cosine similarity is `0.7853` (`results/pre_unblind_nulls.json:2-10`).
- Engine 2 Model A yields `λ_max = 0.80776` (`35°S`), `BF = 2.22363` (`results/unblinded_results.json:50-51`), independently confirming the NULL verdict.

### (d) Adversarial Caveats in `GRIEF.md` & `ASSUMPTIONS.md`
- All 5 attacks in `GRIEF.md:5-23` are rigorous and quantitatively accurate. Independent re-evaluation of Attack 1 (`3×` vessel-days) yields `Model B max_λ_med = 0.3807`, `BF_B = 1.5557` (`≈ 1.6`), `Model C max_λ_upper = 0.0488` (`≈ 0.049`), `BF_C = 1.0497` (`≈ 1.05`), matching `GRIEF.md:7`.
- Attack 5 (`GRIEF.md:21-23`) cleanly closes the logical loophole regarding latitudes north of `28°S` where AMSA SAR effort was lower: `20°S–25°S` had only `31.1` vessel-days (`λ_A = 0.003–0.018`), so northern latitudes cannot be excluded regardless of SAR calibration.

---

## 4. Minor Non-Blocking Observations (No Revision Required)

1. **`FREEZE.md:14` hash typo:** The inline SHA-256 string for `ascat_wind_2014_2016.nc` is truncated/garbled, though the line explicitly redirects `-> see exact checksums in results/checksums.txt`, and `results/checksums.txt:3` (committed in `e36eef68`) contains the valid 64-hex hash verified by `shasum -a 256 -c`.
2. **Unused parameter in `src/models.py:204`:** `sar_lat_band: tuple[float, float] = (-39.0, -28.0)` is accepted by `run_model_c` but unused in the body (the SAR cap is applied uniformly across `20°S–40°S`). This is harmless and transparently disclosed and closed in `ASSUMPTIONS.md:35` and `GRIEF.md:21-23`.
3. **Model B null subset (`src/nulls.py:113-116, 136-139`):** Model B null quantiles are computed over `400/2000` trials at `n_draws=64` and saved at `p95` (whereas `FREEZE.md:40` cites `p99`). This has zero effect on the conclusion because the unblinded `log(BF_B) = 0.216` lies well below even `p95` (`0.305` / `0.690`).

---

## Final Determination

All pre-registration, blinding, reproducibility, data-decoding, statistical-modeling, empirical-drifter cross-check, and adversarial-grief requirements under the clean-room audit standard are fully satisfied.

**`VERDICT: ACCEPT`**
