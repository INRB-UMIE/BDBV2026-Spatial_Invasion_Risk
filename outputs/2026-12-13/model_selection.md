# Model selection — spatiotemporal

_Generated 2026-12-13T14:57:21+0000_

**Featured Bayesian model (two-stage CV composite, recalibrated log-score axis):** `Bayes-M14-fill-geo-tvrw1`
**Stage 1 (fixed-beta specification):** `Bayes-M14-fill-geo`; **stage 2** compared it with its time-varying forms `Bayes-M14-fill-geo-tvrw1`; the frailty forms `Bayes-M14-fill-geo-tvfrailty`, `Bayes-M14-fill-geo-tvrw1frailty` are a secondary analysis, scored but never candidates
**Best renewal model:** _none cross-validated in this evaluation_
**Headline model:** `Bayes-M14-fill-geo-tvrw1` (the featured model; ensembles and rank-only comparators are not candidates)

## Provenance

| Key | Value |
|---|---|
| Selection evaluation | in-memory (this run's CV) |
| Evaluation path | in-memory |
| Selected on data snapshot | LINELIST_13122026 (processed_at 2026-12-13T12:00:00) |
| Predictions computed on snapshot | LINELIST_13122026 (processed_at 2026-12-13T12:00:00) |
| Horizons pooled | 1, 2 |
| Selection rule | All three axes are computed on the rounds AFTER the ascertainment burn-in (cutoff week index >= 7), and AUC-PR skill is scored WITHIN each forecast date (per-date AUC-PR) rather than on all rounds pooled. Excluding the burn-in is a deliberate choice: in the discovery phase where first cases were confirmed partly reflected where surveillance looked first, so those rounds are kept out of the choice of model. Performance is REPORTED over all rounds. Among methods covering the most horizons (partial-CV methods excluded), drop 'spiky' models whose worst-horizon mean rank-of-truth exceeds 1.5x the field median; among the survivors the winner is the lowest CV COMPOSITE — within each horizon models are ranked by AUC-PR skill (desc), mean rank-of-truth (asc) and log score (asc), the three ranks are summed within horizon and then summed across horizons — with ties broken by higher total AUC-PR skill, then lower total rank-of-truth, then lower log score. Gates fall back to the ungated set if they would leave nothing. Log-score axis: RECALIBRATED (16b prequential delta; INVASION_SELECT_ON_RECAL=TRUE), so the axis measures refinement rather than calibration-in-the-large. |
| Selection basis | per_date_post_burnin |
| Pick under the PREVIOUS rule (pooled AUC-PR, all rounds) | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 10, margin 11) — same pick |
| Log-score axis | recalibrated (INVASION_SELECT_ON_RECAL = TRUE) |
| Post-burn-in rounds with a fitted delta (featured model; the rest score at delta = 1) | h1: 18 of 23; h2: 18 of 23 |
| Pick under RAW axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 10, margin 16) |
| Pick under RECALIBRATED axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 10, margin 13) |
| Axis sensitivity | none — the same model wins on both axes |
| Selection stability (zone bootstrap) | `Bayes-M14-fill-geo-tvrw1` 74%; `Bayes-M16-fill-geo` 10%; `Bayes-M14-fill-geo` 10% — kernel M14-fill 85%, M16-fill 13%, M10-fill 2%, M13c-fill 0% |
| Cross-check (Bayesian) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |
| Cross-check (renewal) | no pipeline pick to compare (family not featured) |
| Cross-check (headline) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |

### Stage 1: fixed-beta Bayesian model leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo` | 59.17 | yes | 34.5 / 24.7 | 38.2 / 43.7 | 0.015 / 0.026 | 45.9 / 30.9 |
| 2 | `Bayes-M10-fill-geo` | 53.45 | yes | 30.4 / 23.0 | 39.8 / 45.2 | 0.016 / 0.026 | 41.4 / 29.2 |
| 3 | `Bayes-M16-fill-geo` | 49.01 | yes | 27.9 / 21.1 | 38.7 / 44.3 | 0.016 / 0.027 | 41.7 / 28.9 |
| 4 | `Bayes-M13c-fill-geo` | 43.24 | yes | 24.2 / 19.1 | 33.6 / 37.3 | 0.017 / 0.028 | 42.0 / 28.7 |
| 5 | `Bayes-M14-fill-med` | 55.73 | yes | 32.6 / 23.2 | 45.2 / 53.1 | 0.016 / 0.027 | 45.2 / 30.2 |
| 6 | `Bayes-M16-fill-med` | 55.26 | yes | 31.7 / 23.6 | 44.1 / 51.9 | 0.016 / 0.028 | 43.4 / 29.8 |
| 7 | `Bayes-M17-fill-geo` | 41.21 | yes | 23.2 / 18.1 | 37.4 / 41.8 | 0.017 / 0.029 | 41.5 / 28.0 |
| 8 | `Bayes-M10-fill-med` | 51.65 | yes | 29.2 / 22.5 | 47.9 / 56.1 | 0.016 / 0.027 | 40.8 / 28.9 |
| 9 | `Bayes-M13c-fill-med` | 41.77 | yes | 23.7 / 18.0 | 42.5 / 48.2 | 0.017 / 0.029 | 39.8 / 27.1 |
| 10 | `Bayes-M4c-geo` | 33.76 | yes | 19.0 / 14.8 | 42.0 / 43.9 | 0.018 / 0.030 | 32.5 / 23.5 |
| 11 | `Bayes-M17-fill-med` | 43.79 | yes | 25.0 / 18.8 | 49.0 / 56.4 | 0.017 / 0.030 | 40.9 / 27.9 |
| 12 | `Bayes-M4c-med` | 32.13 | yes | 18.6 / 13.6 | 46.5 / 50.1 | 0.018 / 0.030 | 31.9 / 22.1 |
| 13 | `Bayes-M13-fill-geo` | 29.34 | yes | 16.7 / 12.7 | 42.8 / 47.5 | 0.018 / 0.031 | 37.5 / 24.6 |
| 14 | `Bayes-M13-fill-med` | 46.00 | yes | 26.9 / 19.1 | 59.0 / 67.4 | 0.018 / 0.032 | 41.0 / 27.3 |
| 15 | `Bayes-M4-geo` | 24.55 | yes | 14.1 / 10.4 | 49.3 / 51.6 | 0.018 / 0.031 | 29.0 / 19.8 |
| 16 | `Bayes-M8-fill-geo` | 23.34 | yes | 13.5 / 9.8 | 48.8 / 51.7 | 0.018 / 0.032 | 32.3 / 21.5 |
| 17 | `Bayes-M4-med` | 30.31 | yes | 17.6 / 12.7 | 65.2 / 71.6 | 0.019 / 0.032 | 31.1 / 20.8 |
| 18 | `Bayes-M8-fill-med` | 28.86 | yes | 16.1 / 12.8 | 64.4 / 70.9 | 0.019 / 0.033 | 33.1 / 23.3 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

### Stage 2: the stage-1 specification and its time-varying forms leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo-tvrw1` | 57.64 | yes | 33.1 / 24.5 | 37.0 / 42.0 | 0.015 / 0.025 | 46.0 / 31.2 |
| 2 | `Bayes-M14-fill-geo` | 59.17 | yes | 34.5 / 24.7 | 38.2 / 43.7 | 0.015 / 0.026 | 45.9 / 30.9 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

_(no Best-renewal models in the evaluation)_
