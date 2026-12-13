# MH370 Pelagic Longliner Negative Evidence (March–June 2014)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25164980.svg)](https://doi.org/10.5281/zenodo.25164980)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC_BY_4.0-lightgrey.svg)](LICENSE)

A pre-registered, blind-refereed Bayesian negative-evidence audit testing whether the absence of confirmed Malaysia Airlines Flight 370 (MH370) floating debris sightings from commercial pelagic longline fishing fleets during **March–June 2014** can exclude any candidate 7th-arc crash latitude in `20°S–40°S`.

## Key Finding: Clean Null / Insufficient Negative Evidence

Using the official Indian Ocean Tuna Commission (IOTC) catch-effort dataset (**`12,299,228` hooks / `5,069.7` vessel-days** in `15°S–45°S, 70°E–120°E`), two independent drift plume engines (SODA 2014 + ASCAT 2014 vs. model-free NOAA GDP drifters), and **5,000 pre-unblinding null and synthetic injection trials**:

- Real March–June 2014 pelagic longline effort peaked sharply in **`30°S–40°S` (`4,441` vessel-days)** compared to **`20°S–25°S` (`31` vessel-days)**.
- **Yet all three statistical models yield a CLEAN NULL** — insufficient negative evidence to exclude *any* 7th-arc latitude:

| Model / Engine | Max Expected Sightings (`lat`) | `BF_max/min` | `log(BF_span)` | Pre-Unblinding Null `p95` (Perm / Hist) | Verdict |
|---|---:|---:|---:|---:|---|
| **Model A** (Deterministic Poisson Visual-Encounter, Engine 1 SODA+ASCAT) | `0.5426` (`36°S`) | **1.715** | `0.539` | `1.162` / `3.486` | **NULL** |
| **Model B** (Hierarchical Gamma-Poisson, 512 Sobol QMC draws) | `0.1269` med (`36°S`) | **1.241** | `0.216` | `0.305` / `0.690` | **NULL** |
| **Model C** (AMSA-SAR Counterfactual Upper Bound) | `0.0163` upper (`36°S`) | **1.016** | `0.016` | `0.035` / `0.105` | **NULL** |
| **Engine 2 Cross-Check** (Model-Free NOAA GDP Drifters, Model A) | `0.8078` (`35°S`) | **2.224** | `0.799` | — | **NULL** |
| **Windage Sensitivity** (`w=0.00` / `w=0.03`, Model A) | — | **2.382 / 1.905** | `0.868 / 0.645` | — | **NULL** |

Why the null is physically unavoidable:
1. **Tiny swept area:** Even in the highest-effort southern bluefin / albacore belt (`30°S–40°S`), a pelagic longliner's daylight visual swath (`~40 km²/vessel-day`) is tiny compared to `5°×5°` ocean cells (`~267,000 km²`).
2. **AMSA SAR upper bound (Model C):** The March–April 2014 dedicated AMSA aerial/surface SAR search swept `~2.0M km²` net with `p_report = 1.0` and observed `0` confirmed MH370 debris items. Requiring 95% CL consistency (`λ_SAR <= 3.0`) caps expected longliner sightings at **`λ <= 0.0163`** — just **`0.54%`** of AMSA SAR's effective search-and-report power.
3. **Northern latitudes (`20°S–27°S`):** Outside the primary AMSA SAR box, longline effort drops by `~50–100×` (`31` vessel-days in `20°S–25°S`), so northern latitudes cannot be excluded regardless of SAR calibration.

## Pre-Registration, Verification & Audit

- **Pre-registration & blinding:** Protocol (`FREEZE.md`), assumptions (`ASSUMPTIONS.md`), pipeline code (`src/`), tests (`tests/`), and 5,000 pre-unblinding trials (`results/pre_unblind_nulls.json`) were frozen and committed (`e36eef68`) *before* unblinding 2014 spatial overlap (`202f5797`).
- **Pre-unblinding calibration (`5,000` trials):** `100.0%` high-effort exclusion recovery (Models A & B); `92.3%` positive-sighting localization (`±3°`); `0.0%` low-effort false-exclusion rate (`BF > 10`) across Models A, B, and C.
- **Plume cross-check:** `21/21` candidate latitudes matched `41–86` real NOAA GDP drifters (median `76`), with June centroid agreement `1.80°` lat, `1.40°` lon and 4-month occupancy cosine similarity `0.785`.
- **Independent blind refereeing:** Audited under a clean-room protocol with bit-for-bit fresh-clone reproducibility (`REFEREE_R1.md`: **`VERDICT: ACCEPT`**).
- **Adversarial caveats:** Five stress tests (IUU fleets, `10×` debris abundance, `5°×5°` front clustering, late-2014 drift, and northern SAR boundary) are documented in `GRIEF.md`.

## Repository Contents

- `src/` — 7th-arc spherical geometry (`arc.py`), IOTC CWP & ocean data loaders (`data_io.py`), dual drift plume engines (`plume.py`), Models A/B/C (`models.py`), pre-unblinding null/injection suite (`nulls.py`), and runners (`run_pre_unblind.py`, `run_unblind.py`).
- `tests/test_pipeline.py` — 8 unit and regression tests (including the executable 2014 blinding guard).
- `results/` — SHA-256 checksums (`checksums.txt`), 5,000-trial pre-unblinding calibration (`pre_unblind_nulls.json`), and full 21-latitude unblinded output (`unblinded_results.json`).
- `FREEZE.md`, `ASSUMPTIONS.md`, `GRIEF.md`, `STATUS.md`, `REFEREE_R1.md`, `LAUNCH_FACTS.md` — full pre-registration, audit, and provenance trail.

## Quickstart & Reproduction

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -e . pytest
pytest -v
```

To re-run the full pre-unblinding and unblinding pipelines from raw public datasets, download the official IOTC `CE` dataset (`https://iotc.org/data/datasets/latest/CE/All`) to `data/IOTC-DATASETS-2026-11-24-EF-1952-2025.csv` and place the SODA 2014, ASCAT 2014, and NOAA GDP NetCDF/NPZ files in `data/ocean/` (or set `MH370_OCEAN_DATA_DIR`), verify `results/checksums.txt`, and run:

```bash
python -m src.run_pre_unblind
python -m src.run_unblind
```

## Citation

If you use this code, data, or analysis, please cite:

> Pinho, R. (2026). *Pelagic Longliner Negative Evidence Along the MH370 7th Arc (March–June 2014): Pre-Registered Null-Result Analysis Using Official IOTC Effort and Dual Drift Plume Engines* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25164980 (Concept DOI: `10.5281/zenodo.25164979`).

See [`CITATION.cff`](CITATION.cff) for machine-readable citation metadata.

## AI-Assistance Disclosure

Directed by Ricardo Pinho (ORCID: [0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599)); analysis and independent blind CLEAN_ROOM refereeing performed by AI agents; numbers reproduced from a fresh clone. Not externally peer-reviewed.

## License

Licensed under [CC-BY-4.0](LICENSE).
