# Model selection — spatiotemporal

_Generated 2026-12-08T14:31:00+0000_

**Featured Bayesian model (two-stage CV composite, recalibrated log-score axis):** `Bayes-M14-fill-geo-tvrw1`
**Stage 1 (fixed-beta specification):** `Bayes-M14-fill-geo`; **stage 2** compared it with its time-varying forms `Bayes-M14-fill-geo-tvrw1`; the frailty forms `Bayes-M14-fill-geo-tvfrailty`, `Bayes-M14-fill-geo-tvrw1frailty` are a secondary analysis, scored but never candidates
**Best renewal model:** _none cross-validated in this evaluation_
**Headline model:** `Bayes-M14-fill-geo-tvrw1` (the featured model; ensembles and rank-only comparators are not candidates)

## Provenance

| Key | Value |
|---|---|
| Selection evaluation | in-memory (this run's CV) |
| Evaluation path | in-memory |
| Selected on data snapshot | LINELIST_08122026 (processed_at 2026-12-08T12:00:00) |
| Predictions computed on snapshot | LINELIST_08122026 (processed_at 2026-12-08T12:00:00) |
| Horizons pooled | 1, 2 |
| Selection rule | All three axes are computed on the rounds AFTER the ascertainment burn-in (cutoff week index >= 7), and AUC-PR skill is scored WITHIN each forecast date (per-date AUC-PR) rather than on all rounds pooled. Excluding the burn-in is a deliberate choice: in the discovery phase where first cases were confirmed partly reflected where surveillance looked first, so those rounds are kept out of the choice of model. Performance is REPORTED over all rounds. Among methods covering the most horizons (partial-CV methods excluded), drop 'spiky' models whose worst-horizon mean rank-of-truth exceeds 1.5x the field median; among the survivors the winner is the lowest CV COMPOSITE — within each horizon models are ranked by AUC-PR skill (desc), mean rank-of-truth (asc) and log score (asc), the three ranks are summed within horizon and then summed across horizons — with ties broken by higher total AUC-PR skill, then lower total rank-of-truth, then lower log score. Gates fall back to the ungated set if they would leave nothing. Log-score axis: RECALIBRATED (16b prequential delta; INVASION_SELECT_ON_RECAL=TRUE), so the axis measures refinement rather than calibration-in-the-large. |
| Selection basis | per_date_post_burnin |
| Pick under the PREVIOUS rule (pooled AUC-PR, all rounds) | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 11, margin 6) — same pick |
| Log-score axis | recalibrated (INVASION_SELECT_ON_RECAL = TRUE) |
| Post-burn-in rounds with a fitted delta (featured model; the rest score at delta = 1) | h1: 17 of 22; h2: 17 of 22 |
| Pick under RAW axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 11, margin 9) |
| Pick under RECALIBRATED axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 11, margin 9) |
| Axis sensitivity | none — the same model wins on both axes |
| Selection stability (zone bootstrap) | `Bayes-M14-fill-geo-tvrw1` 69%; `Bayes-M16-fill-geo` 15%; `Bayes-M10-fill-geo` 8% — kernel M14-fill 75%, M16-fill 16%, M10-fill 8%, M13c-fill 1% |
| Cross-check (Bayesian) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |
| Cross-check (renewal) | no pipeline pick to compare (family not featured) |
| Cross-check (headline) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |

### Stage 1: fixed-beta Bayesian model leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo` | 60.45 | yes | 35.8 / 24.6 | 46.2 / 43.1 | 0.015 / 0.026 | 51.2 / 32.0 |
| 2 | `Bayes-M10-fill-geo` | 55.52 | yes | 32.4 / 23.1 | 47.7 / 44.7 | 0.016 / 0.027 | 46.7 / 30.3 |
| 3 | `Bayes-M16-fill-geo` | 50.14 | yes | 29.3 / 20.9 | 44.2 / 41.7 | 0.016 / 0.028 | 47.1 / 29.7 |
| 4 | `Bayes-M13c-fill-geo` | 45.62 | yes | 25.7 / 19.9 | 41.0 / 39.2 | 0.016 / 0.029 | 48.9 / 29.8 |
| 5 | `Bayes-M14-fill-med` | 57.18 | yes | 33.6 / 23.6 | 57.4 / 55.2 | 0.016 / 0.027 | 50.2 / 31.2 |
| 6 | `Bayes-M16-fill-med` | 52.98 | yes | 31.1 / 21.9 | 53.7 / 52.0 | 0.016 / 0.029 | 48.3 / 30.5 |
| 7 | `Bayes-M17-fill-geo` | 42.67 | yes | 24.7 / 18.0 | 44.8 / 43.3 | 0.017 / 0.029 | 48.1 / 28.1 |
| 8 | `Bayes-M10-fill-med` | 52.43 | yes | 30.4 / 22.0 | 61.9 / 59.7 | 0.016 / 0.028 | 44.4 / 28.9 |
| 9 | `Bayes-M13c-fill-med` | 43.05 | yes | 24.9 / 18.2 | 51.8 / 50.7 | 0.017 / 0.030 | 47.0 / 28.9 |
| 10 | `Bayes-M4c-geo` | 35.87 | yes | 20.3 / 15.6 | 49.3 / 46.0 | 0.017 / 0.030 | 34.2 / 23.5 |
| 11 | `Bayes-M17-fill-med` | 43.51 | yes | 24.8 / 18.7 | 61.5 / 60.1 | 0.017 / 0.030 | 44.6 / 28.6 |
| 12 | `Bayes-M13-fill-geo` | 30.58 | yes | 17.5 / 13.0 | 49.4 / 47.8 | 0.017 / 0.030 | 43.6 / 25.3 |
| 13 | `Bayes-M4c-med` | 31.85 | yes | 18.2 / 13.7 | 55.3 / 53.0 | 0.018 / 0.031 | 33.6 / 21.9 |
| 14 | `Bayes-M13-fill-med` | 45.83 | yes | 27.6 / 18.2 | 72.4 / 71.1 | 0.018 / 0.032 | 46.2 / 27.9 |
| 15 | `Bayes-M4-geo` | 24.09 | yes | 13.6 / 10.5 | 55.5 / 52.7 | 0.018 / 0.031 | 26.5 / 19.1 |
| 16 | `Bayes-M8-fill-geo` | 23.48 | yes | 13.4 / 10.0 | 55.5 / 52.7 | 0.018 / 0.031 | 32.8 / 20.7 |
| 17 | `Bayes-M4-med` | 32.01 | yes | 18.7 / 13.3 | 78.6 / 76.5 | 0.019 / 0.032 | 33.0 / 21.4 |
| 18 | `Bayes-M8-fill-med` | 29.94 | yes | 16.8 / 13.1 | 78.9 / 76.4 | 0.019 / 0.033 | 37.6 / 23.1 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

### Stage 2: the stage-1 specification and its time-varying forms leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo-tvrw1` | 59.11 | yes | 34.5 / 24.6 | 44.2 / 41.7 | 0.015 / 0.025 | 50.2 / 32.2 |
| 2 | `Bayes-M14-fill-geo` | 60.45 | yes | 35.8 / 24.6 | 46.2 / 43.1 | 0.015 / 0.026 | 51.2 / 32.0 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

_(no Best-renewal models in the evaluation)_
