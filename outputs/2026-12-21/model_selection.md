# Model selection — spatiotemporal

_Generated 2026-12-22T15:32:12+0000_

**Featured Bayesian model (two-stage CV composite, recalibrated log-score axis):** `Bayes-M14-fill-geo-tvrw1`
**Stage 1 (fixed-beta specification):** `Bayes-M14-fill-geo`; **stage 2** compared it with its time-varying forms `Bayes-M14-fill-geo-tvrw1`; the frailty forms `Bayes-M14-fill-geo-tvfrailty`, `Bayes-M14-fill-geo-tvrw1frailty` are a secondary analysis, scored but never candidates
**Best renewal model:** _none cross-validated in this evaluation_
**Headline model:** `Bayes-M14-fill-geo-tvrw1` (the featured model; ensembles and rank-only comparators are not candidates)

## Provenance

| Key | Value |
|---|---|
| Selection evaluation | in-memory (this run's CV) |
| Evaluation path | in-memory |
| Selected on data snapshot | LINELIST_21122026 (processed_at 2026-12-21T12:00:00) |
| Predictions computed on snapshot | LINELIST_21122026 (processed_at 2026-12-21T12:00:00) |
| Horizons pooled | 1, 2 |
| Selection rule | All three axes are computed on the rounds AFTER the ascertainment burn-in (cutoff week index >= 7), and AUC-PR skill is scored WITHIN each forecast date (per-date AUC-PR) rather than on all rounds pooled. Excluding the burn-in is a deliberate choice: in the discovery phase where first cases were confirmed partly reflected where surveillance looked first, so those rounds are kept out of the choice of model. Performance is REPORTED over all rounds. Among methods covering the most horizons (partial-CV methods excluded), drop 'spiky' models whose worst-horizon mean rank-of-truth exceeds 1.5x the field median; among the survivors the winner is the lowest CV COMPOSITE — within each horizon models are ranked by AUC-PR skill (desc), mean rank-of-truth (asc) and log score (asc), the three ranks are summed within horizon and then summed across horizons — with ties broken by higher total AUC-PR skill, then lower total rank-of-truth, then lower log score. Gates fall back to the ungated set if they would leave nothing. Log-score axis: RECALIBRATED (16b prequential delta; INVASION_SELECT_ON_RECAL=TRUE), so the axis measures refinement rather than calibration-in-the-large. |
| Selection basis | per_date_post_burnin |
| Pick under the PREVIOUS rule (pooled AUC-PR, all rounds) | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 9, margin 10) — same pick |
| Log-score axis | recalibrated (INVASION_SELECT_ON_RECAL = TRUE) |
| Post-burn-in rounds with a fitted delta (featured model; the rest score at delta = 1) | h1: 19 of 24; h2: 19 of 24 |
| Pick under RAW axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 9, margin 16) |
| Pick under RECALIBRATED axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 9, margin 14) |
| Axis sensitivity | none — the same model wins on both axes |
| Selection stability (zone bootstrap) | `Bayes-M14-fill-geo-tvrw1` 76%; `Bayes-M16-fill-geo` 10%; `Bayes-M14-fill-geo` 5% — kernel M14-fill 82%, M16-fill 14%, M10-fill 3%, M13c-fill 1% |
| Cross-check (Bayesian) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |
| Cross-check (renewal) | no pipeline pick to compare (family not featured) |
| Cross-check (headline) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |

### Stage 1: fixed-beta Bayesian model leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo` | 60.79 | yes | 36.8 / 24.0 | 42.9 / 40.3 | 0.015 / 0.025 | 51.2 / 31.8 |
| 2 | `Bayes-M10-fill-geo` | 53.11 | yes | 31.8 / 21.3 | 44.2 / 42.5 | 0.015 / 0.026 | 44.2 / 29.7 |
| 3 | `Bayes-M16-fill-geo` | 49.69 | yes | 29.4 / 20.3 | 43.1 / 40.8 | 0.015 / 0.027 | 44.6 / 29.9 |
| 4 | `Bayes-M13c-fill-geo` | 47.27 | yes | 28.0 / 19.3 | 37.1 / 36.7 | 0.016 / 0.028 | 43.7 / 29.1 |
| 5 | `Bayes-M14-fill-med` | 56.98 | yes | 33.8 / 23.2 | 53.3 / 51.8 | 0.015 / 0.026 | 45.6 / 31.2 |
| 6 | `Bayes-M16-fill-med` | 53.87 | yes | 32.1 / 21.8 | 50.9 / 50.1 | 0.016 / 0.027 | 45.3 / 29.9 |
| 7 | `Bayes-M17-fill-geo` | 43.27 | yes | 25.8 / 17.5 | 41.0 / 40.8 | 0.016 / 0.028 | 44.2 / 28.0 |
| 8 | `Bayes-M10-fill-med` | 52.89 | yes | 30.9 / 22.0 | 56.9 / 55.9 | 0.015 / 0.027 | 44.4 / 30.0 |
| 9 | `Bayes-M13c-fill-med` | 42.55 | yes | 24.5 / 18.1 | 47.0 / 47.0 | 0.016 / 0.028 | 40.9 / 27.8 |
| 10 | `Bayes-M4c-geo` | 34.65 | yes | 20.2 / 14.5 | 44.8 / 43.6 | 0.017 / 0.029 | 35.2 / 24.1 |
| 11 | `Bayes-M17-fill-med` | 43.33 | yes | 25.1 / 18.3 | 56.4 / 56.1 | 0.016 / 0.029 | 41.7 / 28.0 |
| 12 | `Bayes-M13-fill-geo` | 29.72 | yes | 17.2 / 12.6 | 45.6 / 45.8 | 0.017 / 0.030 | 37.4 / 25.0 |
| 13 | `Bayes-M4c-med` | 31.66 | yes | 18.1 / 13.6 | 50.4 / 49.5 | 0.017 / 0.030 | 33.7 / 22.4 |
| 14 | `Bayes-M13-fill-med` | 46.36 | yes | 27.2 / 19.1 | 65.9 / 66.6 | 0.017 / 0.030 | 40.5 / 28.2 |
| 15 | `Bayes-M4-geo` | 22.96 | yes | 13.1 / 9.9 | 51.8 / 50.4 | 0.018 / 0.030 | 28.5 / 19.7 |
| 16 | `Bayes-M8-fill-geo` | 22.43 | yes | 13.0 / 9.4 | 50.8 / 50.1 | 0.018 / 0.031 | 30.9 / 21.1 |
| 17 | `Bayes-M4-med` | 31.19 | yes | 18.5 / 12.7 | 72.4 / 71.9 | 0.018 / 0.031 | 32.3 / 21.3 |
| 18 | `Bayes-M8-fill-med` | 29.34 | yes | 16.6 / 12.7 | 70.4 / 71.3 | 0.018 / 0.032 | 33.6 / 23.6 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

### Stage 2: the stage-1 specification and its time-varying forms leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo-tvrw1` | 58.44 | yes | 34.1 / 24.3 | 40.8 / 39.2 | 0.014 / 0.024 | 49.1 / 32.2 |
| 2 | `Bayes-M14-fill-geo` | 60.79 | yes | 36.8 / 24.0 | 42.9 / 40.3 | 0.015 / 0.025 | 51.2 / 31.8 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

_(no Best-renewal models in the evaluation)_
