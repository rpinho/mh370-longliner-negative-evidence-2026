# LAUNCH_FACTS.md — MH370 Pelagic Longliner Negative Evidence (2026)

> **SOCIAL EMBARGO: no X/social until Ricardo's green light**
> Do NOT post anything to X, Instagram, TikTok, or any other social media, and do NOT contact any search operator, government agency, or family member.

## Publication & Provenance
- **Repository:** https://github.com/rpinho/mh370-longliner-negative-evidence-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25164980 (Concept DOI: `10.5281/zenodo.25164979`; Record: https://zenodo.org/records/25164980)
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing (R1) performed by AI agents; numbers reproduced from a fresh clone. Not externally peer-reviewed.
- **Independent Blind Referee Verdict:** R1 **`VERDICT: ACCEPT`** (`8/8` pytest passed; peak RSS `< 0.22 GB` across all scripts; fresh-clone bit-for-bit reproducibility verified — see `REFEREE_R1.md`).
- **License:** CC-BY-4.0 (`LICENSE`).
- **Pre-Registration Commit:** `FREEZE.md` committed prior to unblinding (`e36eef689aa429dc8bb3de69e4fc872ba1354ab8`, verified unaltered); R1 audited commit `202f57976610355e1051c84d042dd77767138c68` (Lead #57).

## Verified R1 Headline Numbers

### 1. Official Public Data Inputs
- **IOTC Pelagic Longline Effort (March–June 2014):** Official IOTC `CE` dataset (`IOTC-DATASETS-2026-11-24-EF-1952-2025.csv`, `YEAR == 2014`, `FISHERY_GROUP_CODE == 'LL'`, single-month strata Mar–Jun) in Southeast Indian Ocean (`15°S–45°S, 70°E–120°E`): **`12,299,228` hooks** / **`5,069.7` vessel-days** (`857` grid rows; `150` `FDAYS`, `0` `TRIPS`, at `2,500` hooks/vessel-day).
- **Spatial Effort Contrast (`75°E–115°E`):** Effort peaks heavily in **`30°S–40°S`** with **`4,441` vessel-days** (`30°S–35°S`: `5.91M` hooks / `2,423.1` vessel-days; `35°S–40°S`: `5.05M` hooks / `2,018.0` vessel-days) versus **`20°S–25°S`** with only **`31` vessel-days** (`77.7k` hooks / `31.1` vessel-days).
- **Dual Independent Drift Plume Engines:**
  - **Engine 1 (Physics-Driven):** SODA 2014 surface currents + ASCAT 2014 winds (`w = 0.02` baseline, sensitivity `0.00–0.03`) + NOAA GDP eddy diffusivity.
  - **Engine 2 (Model-Free Empirical Cross-Check):** Real NOAA GDP drifter trajectories (`2005–2024`), `41–86` drifters per candidate latitude (median `76` across all `21/21` latitudes), with June centroid agreement `1.80°` lat, `1.40°` lon and 4-month occupancy cosine similarity `0.785`.

### 2. Pre-Unblinding 5,000-Trial Calibration (`results/pre_unblind_nulls.json`)
- **Total trials:** `5,000` (`2,000` spatial-permutation nulls + `2,000` non-2014 historical scrambled-effort nulls + `1,000` synthetic injections).
- **High-effort exclusion recovery:** **`100.0%`** (Models A & B).
- **Positive-sighting localization (`±3°`):** **`92.3%`** (`277/300`).
- **Low-effort false-exclusion rate (`BF > 10`):** **`0.0%`** (Models A, B, C).

### 3. Unblinded Verdict: CLEAN NULL / INSUFFICIENT NEGATIVE EVIDENCE (`results/unblinded_results.json`)
All three statistical models fail the pre-registered exclusion thresholds — commercial pelagic longline fleets provide **no statistically significant negative evidence** to exclude any 7th-arc latitude in `20°S–40°S`:
- **Model A (Deterministic Poisson Visual-Encounter, Engine 1):** `BF = 1.715` (`log BF = 0.539`), `λ_max = 0.5426` at `36°S` (below pre-unblinding null `p95`: `1.162` perm / `3.486` hist) → **NULL**.
- **Model B (Hierarchical Overdispersed Gamma-Poisson, 512 Sobol QMC draws):** `BF = 1.241` (`log BF = 0.216`), `λ_med_max = 0.1269` at `36°S` (below null `p95`: `0.305` perm / `0.690` hist) → **NULL**.
- **Model C (AMSA-SAR Counterfactual Upper Bound):** `BF = 1.016` (`log BF = 0.016`), capping expected longliner sightings at **`λ <= 0.0163`** (`36°S`), which is **`0.54%`** of AMSA SAR's effective search-and-report power → **NULL**.
- **Engine 2 Cross-Check (Model-Free NOAA GDP Drifters, Model A):** `BF = 2.224` (`log BF = 0.799`), `λ_max = 0.8078` at `35°S` → **NULL**.
- **Windage Sensitivity (`w = 0.00` / `w = 0.03`, Model A):** `BF = 2.382 / 1.905` → **NULL**.
