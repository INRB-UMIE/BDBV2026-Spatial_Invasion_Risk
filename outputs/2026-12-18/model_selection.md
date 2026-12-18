# Model selection — spatiotemporal

_Generated 2026-12-18T15:42:01+0000_

**Featured Bayesian model (two-stage CV composite, recalibrated log-score axis):** `Bayes-M14-fill-geo-tvrw1`
**Stage 1 (fixed-beta specification):** `Bayes-M14-fill-geo`; **stage 2** compared it with its time-varying forms `Bayes-M14-fill-geo-tvrw1`; the frailty forms `Bayes-M14-fill-geo-tvfrailty`, `Bayes-M14-fill-geo-tvrw1frailty` are a secondary analysis, scored but never candidates
**Best renewal model:** _none cross-validated in this evaluation_
**Headline model:** `Bayes-M14-fill-geo-tvrw1` (the featured model; ensembles and rank-only comparators are not candidates)

## Provenance

| Key | Value |
|---|---|
| Selection evaluation | in-memory (this run's CV) |
| Evaluation path | in-memory |
| Selected on data snapshot | LINELIST_18122026 (processed_at 2026-12-18T12:00:00) |
| Predictions computed on snapshot | LINELIST_18122026 (processed_at 2026-12-18T12:00:00) |
| Horizons pooled | 1, 2 |
| Selection rule | All three axes are computed on the rounds AFTER the ascertainment burn-in (cutoff week index >= 7), and AUC-PR skill is scored WITHIN each forecast date (per-date AUC-PR) rather than on all rounds pooled. Excluding the burn-in is a deliberate choice: in the discovery phase where first cases were confirmed partly reflected where surveillance looked first, so those rounds are kept out of the choice of model. Performance is REPORTED over all rounds. Among methods covering the most horizons (partial-CV methods excluded), drop 'spiky' models whose worst-horizon mean rank-of-truth exceeds 1.5x the field median; among the survivors the winner is the lowest CV COMPOSITE — within each horizon models are ranked by AUC-PR skill (desc), mean rank-of-truth (asc) and log score (asc), the three ranks are summed within horizon and then summed across horizons — with ties broken by higher total AUC-PR skill, then lower total rank-of-truth, then lower log score. Gates fall back to the ungated set if they would leave nothing. Log-score axis: RECALIBRATED (16b prequential delta; INVASION_SELECT_ON_RECAL=TRUE), so the axis measures refinement rather than calibration-in-the-large. |
| Selection basis | per_date_post_burnin |
| Pick under the PREVIOUS rule (pooled AUC-PR, all rounds) | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 13, margin 3) — same pick |
| Log-score axis | recalibrated (INVASION_SELECT_ON_RECAL = TRUE) |
| Post-burn-in rounds with a fitted delta (featured model; the rest score at delta = 1) | h1: 19 of 24; h2: 19 of 24 |
| Pick under RAW axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 10, margin 9) |
| Pick under RECALIBRATED axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 10, margin 9) |
| Axis sensitivity | none — the same model wins on both axes |
| Selection stability (zone bootstrap) | `Bayes-M14-fill-geo-tvrw1` 63%; `Bayes-M14-fill-geo` 15%; `Bayes-M16-fill-geo` 14% — kernel M14-fill 79%, M16-fill 15%, M10-fill 3%, M13c-fill 3% |
| Cross-check (Bayesian) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |
| Cross-check (renewal) | no pipeline pick to compare (family not featured) |
| Cross-check (headline) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |

### Stage 1: fixed-beta Bayesian model leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo` | 53.88 | yes | 30.9 / 23.0 | 36.2 / 39.0 | 0.015 / 0.026 | 41.9 / 28.7 |
| 2 | `Bayes-M10-fill-geo` | 51.76 | yes | 29.9 / 21.8 | 38.3 / 41.2 | 0.015 / 0.026 | 42.5 / 27.2 |
| 3 | `Bayes-M13c-fill-geo` | 45.18 | yes | 25.8 / 19.4 | 32.1 / 35.0 | 0.016 / 0.028 | 44.6 / 28.0 |
| 4 | `Bayes-M16-fill-geo` | 49.17 | yes | 27.7 / 21.5 | 41.6 / 39.8 | 0.016 / 0.027 | 42.6 / 28.5 |
| 5 | `Bayes-M14-fill-med` | 49.74 | yes | 28.2 / 21.6 | 42.1 / 46.4 | 0.016 / 0.027 | 42.5 / 28.3 |
| 6 | `Bayes-M17-fill-geo` | 40.74 | yes | 23.1 / 17.7 | 34.5 / 38.2 | 0.016 / 0.029 | 40.9 / 26.2 |
| 7 | `Bayes-M16-fill-med` | 50.87 | yes | 28.7 / 22.2 | 47.1 / 46.3 | 0.016 / 0.028 | 42.3 / 28.6 |
| 8 | `Bayes-M10-fill-med` | 47.96 | yes | 27.6 / 20.4 | 45.8 / 50.4 | 0.016 / 0.027 | 40.4 / 26.4 |
| 9 | `Bayes-M13c-fill-med` | 40.80 | yes | 23.6 / 17.2 | 39.5 / 44.6 | 0.016 / 0.029 | 41.5 / 25.3 |
| 10 | `Bayes-M4c-geo` | 35.13 | yes | 20.0 / 15.1 | 38.3 / 41.8 | 0.017 / 0.030 | 33.3 / 21.4 |
| 11 | `Bayes-M17-fill-med` | 41.42 | yes | 23.3 / 18.2 | 45.8 / 52.3 | 0.017 / 0.030 | 40.1 / 26.0 |
| 12 | `Bayes-M13-fill-geo` | 29.48 | yes | 16.6 / 12.9 | 40.1 / 43.8 | 0.017 / 0.030 | 36.0 / 22.2 |
| 13 | `Bayes-M4c-med` | 32.21 | yes | 18.7 / 13.5 | 43.1 / 47.1 | 0.017 / 0.030 | 32.0 / 19.9 |
| 14 | `Bayes-M13-fill-med` | 41.37 | yes | 23.2 / 18.2 | 54.9 / 64.6 | 0.018 / 0.032 | 39.0 / 25.7 |
| 15 | `Bayes-M4-geo` | 24.42 | yes | 13.8 / 10.6 | 47.0 / 48.9 | 0.018 / 0.031 | 26.1 / 17.4 |
| 16 | `Bayes-M8-fill-geo` | 23.76 | yes | 13.9 / 9.8 | 47.0 / 48.9 | 0.018 / 0.032 | 31.7 / 17.7 |
| 17 | `Bayes-M4-med` | 29.95 | yes | 17.3 / 12.7 | 62.5 / 70.1 | 0.018 / 0.032 | 28.8 / 18.6 |
| 18 | `Bayes-M8-fill-med` | 29.28 | yes | 17.1 / 12.2 | 61.5 / 69.7 | 0.019 / 0.033 | 32.8 / 19.5 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

### Stage 2: the stage-1 specification and its time-varying forms leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo-tvrw1` | 52.06 | yes | 29.9 / 22.2 | 34.5 / 35.8 | 0.014 / 0.024 | 44.7 / 29.1 |
| 2 | `Bayes-M14-fill-geo` | 53.88 | yes | 30.9 / 23.0 | 36.2 / 39.0 | 0.015 / 0.026 | 41.9 / 28.7 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

_(no Best-renewal models in the evaluation)_
