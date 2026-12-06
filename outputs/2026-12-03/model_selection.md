# Model selection — spatiotemporal

_Generated 2026-12-06T13:56:10+0000_

**Featured Bayesian model (two-stage CV composite, recalibrated log-score axis):** `Bayes-M14-fill-geo-tvrw1`
**Stage 1 (fixed-beta specification):** `Bayes-M14-fill-geo`; **stage 2** compared it with its time-varying forms `Bayes-M14-fill-geo-tvrw1`; the frailty forms `Bayes-M14-fill-geo-tvfrailty`, `Bayes-M14-fill-geo-tvrw1frailty` are a secondary analysis, scored but never candidates
**Best renewal model:** _none cross-validated in this evaluation_
**Headline model:** `Bayes-M14-fill-geo-tvrw1` (the featured model; ensembles and rank-only comparators are not candidates)

## Provenance

| Key | Value |
|---|---|
| Selection evaluation | in-memory (this run's CV) |
| Evaluation path | in-memory |
| Selected on data snapshot | LINELIST_03122026 (processed_at 2026-12-03T12:00:00) |
| Predictions computed on snapshot | LINELIST_03122026 (processed_at 2026-12-03T12:00:00) |
| Horizons pooled | 1, 2 |
| Selection rule | All three axes are computed on the rounds AFTER the ascertainment burn-in (cutoff week index >= 7), and AUC-PR skill is scored WITHIN each forecast date (per-date AUC-PR) rather than on all rounds pooled. Excluding the burn-in is a deliberate choice: in the discovery phase where first cases were confirmed partly reflected where surveillance looked first, so those rounds are kept out of the choice of model. Performance is REPORTED over all rounds. Among methods covering the most horizons (partial-CV methods excluded), drop 'spiky' models whose worst-horizon mean rank-of-truth exceeds 1.5x the field median; among the survivors the winner is the lowest CV COMPOSITE — within each horizon models are ranked by AUC-PR skill (desc), mean rank-of-truth (asc) and log score (asc), the three ranks are summed within horizon and then summed across horizons — with ties broken by higher total AUC-PR skill, then lower total rank-of-truth, then lower log score. Gates fall back to the ungated set if they would leave nothing. Log-score axis: RECALIBRATED (16b prequential delta; INVASION_SELECT_ON_RECAL=TRUE), so the axis measures refinement rather than calibration-in-the-large. |
| Selection basis | per_date_post_burnin |
| Pick under the PREVIOUS rule (pooled AUC-PR, all rounds) | `Bayes-M14-fill-geo` (kernel M14-fill, form fixed; stage 1 `Bayes-M14-fill-geo`: composite 10, margin 11) — **differs from the current pick** |
| Log-score axis | recalibrated (INVASION_SELECT_ON_RECAL = TRUE) |
| Post-burn-in rounds with a fitted delta (featured model; the rest score at delta = 1) | h1: 17 of 22; h2: 17 of 22 |
| Pick under RAW axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 11, margin 5) |
| Pick under RECALIBRATED axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 11, margin 5) |
| Axis sensitivity | none — the same model wins on both axes |
| Selection stability (zone bootstrap) | `Bayes-M14-fill-geo-tvrw1` 55%; `Bayes-M14-fill-geo` 18%; `Bayes-M16-fill-geo` 15% — kernel M14-fill 73%, M16-fill 16%, M10-fill 7%, M13c-fill 4% |
| Cross-check (Bayesian) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |
| Cross-check (renewal) | no pipeline pick to compare (family not featured) |
| Cross-check (headline) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |

### Stage 1: fixed-beta Bayesian model leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo` | 50.31 | yes | 27.3 / 23.0 | 41.4 / 40.4 | 0.016 / 0.027 | 32.6 / 27.9 |
| 2 | `Bayes-M10-fill-geo` | 50.06 | yes | 28.1 / 22.0 | 43.3 / 42.2 | 0.016 / 0.028 | 33.1 / 27.4 |
| 3 | `Bayes-M16-fill-geo` | 44.74 | yes | 24.2 / 20.5 | 47.1 / 40.6 | 0.016 / 0.029 | 30.9 / 25.9 |
| 4 | `Bayes-M13c-fill-geo` | 42.14 | yes | 22.7 / 19.4 | 36.4 / 35.9 | 0.017 / 0.030 | 31.3 / 26.0 |
| 5 | `Bayes-M14-fill-med` | 46.03 | yes | 25.0 / 21.0 | 48.3 / 48.5 | 0.016 / 0.029 | 32.2 / 26.8 |
| 6 | `Bayes-M17-fill-geo` | 39.82 | yes | 21.7 / 18.1 | 39.2 / 39.8 | 0.017 / 0.031 | 31.4 / 25.3 |
| 7 | `Bayes-M16-fill-med` | 47.53 | yes | 26.8 / 20.7 | 52.7 / 47.7 | 0.017 / 0.030 | 32.6 / 27.1 |
| 8 | `Bayes-M10-fill-med` | 44.04 | yes | 24.2 / 19.9 | 52.9 / 52.5 | 0.017 / 0.030 | 32.2 / 26.3 |
| 9 | `Bayes-M13c-fill-med` | 38.54 | yes | 20.9 / 17.6 | 44.7 / 46.4 | 0.017 / 0.031 | 30.4 / 25.5 |
| 10 | `Bayes-M4c-geo` | 31.36 | yes | 16.7 / 14.7 | 45.4 / 43.7 | 0.018 / 0.032 | 25.8 / 22.1 |
| 11 | `Bayes-M17-fill-med` | 38.63 | yes | 20.9 / 17.8 | 51.7 / 54.2 | 0.018 / 0.032 | 30.5 / 25.7 |
| 12 | `Bayes-M13-fill-geo` | 27.46 | yes | 14.7 / 12.8 | 43.8 / 45.2 | 0.018 / 0.033 | 28.1 / 22.9 |
| 13 | `Bayes-M4c-med` | 28.57 | yes | 15.6 / 12.9 | 50.3 / 49.4 | 0.018 / 0.033 | 26.3 / 21.0 |
| 14 | `Bayes-M13-fill-med` | 38.18 | yes | 20.6 / 17.6 | 61.3 / 66.8 | 0.019 / 0.034 | 29.9 / 25.6 |
| 15 | `Bayes-M4-geo` | 23.07 | yes | 12.7 / 10.4 | 52.1 / 51.2 | 0.019 / 0.034 | 21.7 / 18.7 |
| 16 | `Bayes-M8-fill-geo` | 21.95 | yes | 12.2 / 9.7 | 53.0 / 51.2 | 0.019 / 0.034 | 25.7 / 20.2 |
| 17 | `Bayes-M4-med` | 27.00 | yes | 14.9 / 12.1 | 69.8 / 73.0 | 0.019 / 0.035 | 24.6 / 19.5 |
| 18 | `Bayes-M8-fill-med` | 26.87 | yes | 14.5 / 12.4 | 68.9 / 72.9 | 0.020 / 0.036 | 26.7 / 22.0 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

### Stage 2: the stage-1 specification and its time-varying forms leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo-tvrw1` | 50.64 | yes | 27.6 / 23.1 | 39.4 / 33.6 | 0.015 / 0.028 | 32.7 / 28.0 |
| 2 | `Bayes-M14-fill-geo` | 50.31 | yes | 27.3 / 23.0 | 41.4 / 40.4 | 0.016 / 0.027 | 32.6 / 27.9 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

_(no Best-renewal models in the evaluation)_
