# Model selection — spatiotemporal

_Generated 2026-11-29T13:16:25+0000_

**Featured Bayesian model (two-stage CV composite, recalibrated log-score axis):** `Bayes-M14-fill-geo-tvrw1`
**Stage 1 (fixed-beta specification):** `Bayes-M14-fill-geo`; **stage 2** compared it with its time-varying forms `Bayes-M14-fill-geo-tvrw1`; the frailty forms `Bayes-M14-fill-geo-tvfrailty`, `Bayes-M14-fill-geo-tvrw1frailty` are a secondary analysis, scored but never candidates
**Best renewal model:** _none cross-validated in this evaluation_
**Headline model:** `Bayes-M14-fill-geo-tvrw1` (the featured model; ensembles and rank-only comparators are not candidates)

## Provenance

| Key | Value |
|---|---|
| Selection evaluation | in-memory (this run's CV) |
| Evaluation path | in-memory |
| Selected on data snapshot | LINELIST_29112026 (processed_at 2026-11-29T12:00:00) |
| Predictions computed on snapshot | LINELIST_29112026 (processed_at 2026-11-29T12:00:00) |
| Horizons pooled | 1, 2 |
| Selection rule | All three axes are computed on the rounds AFTER the ascertainment burn-in (cutoff week index >= 7), and AUC-PR skill is scored WITHIN each forecast date (per-date AUC-PR) rather than on all rounds pooled. Excluding the burn-in is a deliberate choice: in the discovery phase where first cases were confirmed partly reflected where surveillance looked first, so those rounds are kept out of the choice of model. Performance is REPORTED over all rounds. Among methods covering the most horizons (partial-CV methods excluded), drop 'spiky' models whose worst-horizon mean rank-of-truth exceeds 1.5x the field median; among the survivors the winner is the lowest CV COMPOSITE — within each horizon models are ranked by AUC-PR skill (desc), mean rank-of-truth (asc) and log score (asc), the three ranks are summed within horizon and then summed across horizons — with ties broken by higher total AUC-PR skill, then lower total rank-of-truth, then lower log score. Gates fall back to the ungated set if they would leave nothing. Log-score axis: RECALIBRATED (16b prequential delta; INVASION_SELECT_ON_RECAL=TRUE), so the axis measures refinement rather than calibration-in-the-large. |
| Selection basis | per_date_post_burnin |
| Pick under the PREVIOUS rule (pooled AUC-PR, all rounds) | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 10, margin 12) — same pick |
| Log-score axis | recalibrated (INVASION_SELECT_ON_RECAL = TRUE) |
| Post-burn-in rounds with a fitted delta (featured model; the rest score at delta = 1) | h1: 16 of 21; h2: 16 of 21 |
| Pick under RAW axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 10, margin 16) |
| Pick under RECALIBRATED axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 10, margin 13) |
| Axis sensitivity | none — the same model wins on both axes |
| Selection stability (zone bootstrap) | `Bayes-M14-fill-geo-tvrw1` 78%; `Bayes-M16-fill-geo` 11%; `Bayes-M14-fill-geo` 6% — kernel M14-fill 84%, M16-fill 13%, M10-fill 3%, M13c-fill 0% |
| Cross-check (Bayesian) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |
| Cross-check (renewal) | no pipeline pick to compare (family not featured) |
| Cross-check (headline) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |

### Stage 1: fixed-beta Bayesian model leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo` | 58.82 | yes | 34.3 / 24.5 | 39.9 / 46.7 | 0.016 / 0.027 | 46.8 / 31.0 |
| 2 | `Bayes-M10-fill-geo` | 53.60 | yes | 30.7 / 22.9 | 41.5 / 48.7 | 0.017 / 0.028 | 41.6 / 29.1 |
| 3 | `Bayes-M16-fill-geo` | 49.20 | yes | 27.9 / 21.3 | 40.3 / 47.8 | 0.017 / 0.029 | 41.9 / 29.1 |
| 4 | `Bayes-M14-fill-med` | 55.80 | yes | 32.3 / 23.5 | 47.6 / 57.4 | 0.017 / 0.028 | 45.1 / 30.5 |
| 5 | `Bayes-M13c-fill-geo` | 42.73 | yes | 24.0 / 18.8 | 35.5 / 40.6 | 0.017 / 0.030 | 42.0 / 28.1 |
| 6 | `Bayes-M16-fill-med` | 54.88 | yes | 31.5 / 23.4 | 46.5 / 56.4 | 0.017 / 0.030 | 43.4 / 29.7 |
| 7 | `Bayes-M17-fill-geo` | 40.20 | yes | 22.4 / 17.8 | 38.9 / 44.8 | 0.018 / 0.031 | 41.1 / 27.8 |
| 8 | `Bayes-M10-fill-med` | 51.42 | yes | 28.9 / 22.5 | 50.6 / 61.4 | 0.017 / 0.029 | 40.7 / 29.0 |
| 9 | `Bayes-M13c-fill-med` | 41.36 | yes | 23.5 / 17.8 | 44.7 / 52.2 | 0.018 / 0.031 | 39.8 / 27.0 |
| 10 | `Bayes-M4c-geo` | 32.59 | yes | 18.3 / 14.3 | 44.4 / 48.0 | 0.019 / 0.031 | 32.0 / 23.0 |
| 11 | `Bayes-M17-fill-med` | 43.51 | yes | 24.9 / 18.6 | 51.3 / 61.2 | 0.018 / 0.031 | 41.0 / 27.8 |
| 12 | `Bayes-M13-fill-geo` | 29.12 | yes | 16.6 / 12.5 | 44.4 / 50.5 | 0.019 / 0.032 | 37.6 / 24.5 |
| 13 | `Bayes-M4c-med` | 30.92 | yes | 17.6 / 13.3 | 49.3 / 54.5 | 0.019 / 0.032 | 31.4 / 22.0 |
| 14 | `Bayes-M13-fill-med` | 45.70 | yes | 26.8 / 18.9 | 61.8 / 73.1 | 0.019 / 0.033 | 41.0 / 27.3 |
| 15 | `Bayes-M4-geo` | 24.07 | yes | 13.8 / 10.2 | 51.6 / 55.9 | 0.019 / 0.033 | 29.1 / 19.7 |
| 16 | `Bayes-M8-fill-geo` | 22.83 | yes | 13.2 / 9.6 | 51.4 / 56.0 | 0.019 / 0.033 | 32.2 / 21.4 |
| 17 | `Bayes-M4-med` | 29.84 | yes | 17.4 / 12.4 | 68.8 / 78.2 | 0.020 / 0.034 | 31.0 / 20.7 |
| 18 | `Bayes-M8-fill-med` | 27.79 | yes | 15.4 / 12.4 | 68.2 / 77.6 | 0.020 / 0.035 | 32.9 / 23.1 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

### Stage 2: the stage-1 specification and its time-varying forms leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo-tvrw1` | 57.90 | yes | 33.2 / 24.7 | 38.6 / 45.3 | 0.016 / 0.026 | 46.2 / 31.3 |
| 2 | `Bayes-M14-fill-geo` | 58.82 | yes | 34.3 / 24.5 | 39.9 / 46.7 | 0.016 / 0.027 | 46.8 / 31.0 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

_(no Best-renewal models in the evaluation)_
