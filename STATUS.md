# STATUS.md — Lead #57 (`mh370_longliner_negative_evidence`)

**Last Updated (UTC):** 2026-12-13T19:27Z  
**Status:** COMPLETE — CLEAN NULL / NON-EXCLUSION VERDICT (PRE-REGISTERED, UNBLINDED, VERIFIED)  
**Freeze Commit:** `e36eef689aa429dc8bb3de69e4fc872ba1354ab8`

## Headline Result
Commercial pelagic longline fishing fleets operating in the Southeast Indian Ocean during **March–June 2014** (`12,299,228` hooks / `5,069.7` vessel-days in `15°S–45°S, 70°E–120°E`, from official IOTC `CE` dataset `IOTC-DATASETS-2026-11-24-EF-1952-2025.csv`) provide **NO statistically significant negative evidence** to exclude any 7th-arc crash latitude in `20°S–40°S`.

Although real 2014 longline effort was heavily concentrated in the southern bluefin / albacore belt (`30°S–35°S`: `5.91M` hooks / `2,423` vessel-days; `35°S–40°S`: `5.05M` hooks / `2,018` vessel-days) compared to `20°S–25°S` (`77.7k` hooks / `31` vessel-days), the visual area swept by pelagic longliners (`~40 km²/vessel-day`) is tiny relative to `5°×5°` ocean cells (`~267,000 km²`) and `<0.6%` of the effective search-and-report power of the March–April 2014 dedicated AMSA SAR search.

## Exact Quantitative Results Across All 3 Independent Models + 2 Plume Engines
| Model / Engine | Max Expected Sightings (`lat`) | `BF_max/min` | `log(BF_span)` | Pre-Unblinding Null `p95` (Perm / Hist) | Verdict |
|---|---:|---:|---:|---:|---|
| **Model A** (Poisson Visual-Encounter, Engine 1 SODA+ASCAT) | `0.5426` (`36°S`) | **1.715** | `0.539` | `1.162` / `3.486` | NULL |
| **Model B** (Hierarchical Gamma-Poisson, 512 QMC draws) | `0.1269` med (`36°S`) | **1.241** | `0.216` | `0.305` / `0.690` | NULL |
| **Model C** (AMSA SAR-Calibrated Upper Bound) | `0.0163` upper (`36°S`) | **1.016** | `0.016` | `0.035` / `0.105` | NULL |
| **Engine 2 Cross-Check** (Model-Free NOAA GDP Drifters, Model A) | `0.8078` (`35°S`) | **2.224** | `0.799` | — | NULL |
| **Windage Sensitivity** (`w=0.00` / `w=0.03`, Model A) | — | **2.382 / 1.905** | `0.868 / 0.645` | — | NULL |

## Verification & Controls
- **Pre-unblinding null & injection suite:** `5,000` trials (`2,000` spatial-permutation + `2,000` non-2014 historical scrambled-effort + `1,000` synthetic injections). High-effort exclusion recovery = `100.0%` (Models A & B); positive-sighting localization (`±3°`) = `92.3%`; low-effort false-exclusion rate (`BF > 10`) = `0.0%` (Models A, B, C).
- **Plume cross-check (Engine 1 vs. Engine 2):** `21/21` latitudes had `41–86` real NOAA GDP drifters (median `76`); June centroid agreement `1.80°` lat, `1.40°` lon; 4-month occupancy cosine similarity `0.785`.
- **Peak RAM:** `0.2047 GB` (pre-unblind), `0.2083 GB` (unblind) — strictly `< 0.30 GB`.
- **Unit & regression tests:** `pytest` `8/8 passed`.
