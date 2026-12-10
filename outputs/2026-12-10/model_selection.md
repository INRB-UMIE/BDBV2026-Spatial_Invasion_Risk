# Model selection — spatiotemporal

_Generated 2026-12-10T13:49:09+0000_

**Featured Bayesian model (two-stage CV composite, recalibrated log-score axis):** `Bayes-M14-fill-geo-tvrw1`
**Stage 1 (fixed-beta specification):** `Bayes-M14-fill-geo`; **stage 2** compared it with its time-varying forms `Bayes-M14-fill-geo-tvrw1`; the frailty forms `Bayes-M14-fill-geo-tvfrailty`, `Bayes-M14-fill-geo-tvrw1frailty` are a secondary analysis, scored but never candidates
**Best renewal model:** _none cross-validated in this evaluation_
**Headline model:** `Bayes-M14-fill-geo-tvrw1` (the featured model; ensembles and rank-only comparators are not candidates)

## Provenance

| Key | Value |
|---|---|
| Selection evaluation | in-memory (this run's CV) |
| Evaluation path | in-memory |
| Selected on data snapshot | LINELIST_10122026 (processed_at 2026-12-10T12:00:00) |
| Predictions computed on snapshot | LINELIST_10122026 (processed_at 2026-12-10T12:00:00) |
| Horizons pooled | 1, 2 |
| Selection rule | All three axes are computed on the rounds AFTER the ascertainment burn-in (cutoff week index >= 7), and AUC-PR skill is scored WITHIN each forecast date (per-date AUC-PR) rather than on all rounds pooled. Excluding the burn-in is a deliberate choice: in the discovery phase where first cases were confirmed partly reflected where surveillance looked first, so those rounds are kept out of the choice of model. Performance is REPORTED over all rounds. Among methods covering the most horizons (partial-CV methods excluded), drop 'spiky' models whose worst-horizon mean rank-of-truth exceeds 1.5x the field median; among the survivors the winner is the lowest CV COMPOSITE — within each horizon models are ranked by AUC-PR skill (desc), mean rank-of-truth (asc) and log score (asc), the three ranks are summed within horizon and then summed across horizons — with ties broken by higher total AUC-PR skill, then lower total rank-of-truth, then lower log score. Gates fall back to the ungated set if they would leave nothing. Log-score axis: RECALIBRATED (16b prequential delta; INVASION_SELECT_ON_RECAL=TRUE), so the axis measures refinement rather than calibration-in-the-large. |
| Selection basis | per_date_post_burnin |
| Pick under the PREVIOUS rule (pooled AUC-PR, all rounds) | `Bayes-M14-fill-geo` (kernel M14-fill, form fixed; stage 1 `Bayes-M14-fill-geo`: composite 9, margin 13) — **differs from the current pick** |
| Log-score axis | recalibrated (INVASION_SELECT_ON_RECAL = TRUE) |
| Post-burn-in rounds with a fitted delta (featured model; the rest score at delta = 1) | h1: 18 of 23; h2: 18 of 23 |
| Pick under RAW axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 11, margin 5) |
| Pick under RECALIBRATED axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 11, margin 5) |
| Axis sensitivity | none — the same model wins on both axes |
| Selection stability (zone bootstrap) | `Bayes-M14-fill-geo-tvrw1` 50%; `Bayes-M14-fill-geo` 27%; `Bayes-M16-fill-geo` 13% — kernel M14-fill 78%, M16-fill 14%, M10-fill 5%, M13c-fill 3% |
| Cross-check (Bayesian) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |
| Cross-check (renewal) | no pipeline pick to compare (family not featured) |
| Cross-check (headline) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |

### Stage 1: fixed-beta Bayesian model leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo` | 51.30 | yes | 27.2 / 24.1 | 39.3 / 38.4 | 0.015 / 0.027 | 32.4 / 28.2 |
| 2 | `Bayes-M10-fill-geo` | 50.55 | yes | 28.4 / 22.2 | 41.7 / 40.8 | 0.016 / 0.028 | 33.1 / 27.5 |
| 3 | `Bayes-M13c-fill-geo` | 43.02 | yes | 23.2 / 19.9 | 34.8 / 34.8 | 0.016 / 0.029 | 31.1 / 25.6 |
| 4 | `Bayes-M16-fill-geo` | 45.35 | yes | 24.5 / 20.9 | 44.5 / 38.7 | 0.016 / 0.028 | 31.1 / 26.2 |
| 5 | `Bayes-M14-fill-med` | 46.95 | yes | 25.2 / 21.7 | 46.2 / 46.5 | 0.016 / 0.028 | 32.2 / 27.2 |
| 6 | `Bayes-M17-fill-geo` | 39.80 | yes | 21.7 / 18.1 | 37.4 / 38.1 | 0.017 / 0.030 | 31.4 / 25.6 |
| 7 | `Bayes-M16-fill-med` | 48.19 | yes | 27.1 / 21.1 | 49.9 / 45.4 | 0.017 / 0.029 | 32.7 / 27.3 |
| 8 | `Bayes-M10-fill-med` | 45.89 | yes | 25.1 / 20.8 | 49.9 / 50.2 | 0.016 / 0.029 | 32.5 / 26.8 |
| 9 | `Bayes-M13c-fill-med` | 38.92 | yes | 21.1 / 17.8 | 42.7 / 44.6 | 0.017 / 0.030 | 30.4 / 25.6 |
| 10 | `Bayes-M4c-geo` | 32.55 | yes | 17.5 / 15.0 | 43.0 / 41.9 | 0.018 / 0.031 | 26.2 / 22.4 |
| 11 | `Bayes-M13-fill-geo` | 28.03 | yes | 15.1 / 12.9 | 42.1 / 43.9 | 0.018 / 0.032 | 28.2 / 22.9 |
| 12 | `Bayes-M17-fill-med` | 39.09 | yes | 21.1 / 18.0 | 49.6 / 52.0 | 0.017 / 0.031 | 30.6 / 25.8 |
| 13 | `Bayes-M4c-med` | 29.56 | yes | 16.3 / 13.2 | 47.6 / 47.4 | 0.018 / 0.032 | 26.6 / 21.2 |
| 14 | `Bayes-M13-fill-med` | 38.48 | yes | 20.8 / 17.7 | 58.2 / 64.3 | 0.018 / 0.033 | 29.9 / 25.6 |
| 15 | `Bayes-M4-geo` | 22.45 | yes | 12.3 / 10.2 | 49.7 / 49.4 | 0.019 / 0.033 | 21.3 / 18.6 |
| 16 | `Bayes-M8-fill-geo` | 22.56 | yes | 12.6 / 9.9 | 50.0 / 49.2 | 0.019 / 0.033 | 25.8 / 20.5 |
| 17 | `Bayes-M4-med` | 27.27 | yes | 15.1 / 12.2 | 66.1 / 70.1 | 0.019 / 0.034 | 24.6 / 19.6 |
| 18 | `Bayes-M8-fill-med` | 26.90 | yes | 15.0 / 11.9 | 65.2 / 70.0 | 0.019 / 0.035 | 26.9 / 21.7 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

### Stage 2: the stage-1 specification and its time-varying forms leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo-tvrw1` | 51.03 | yes | 27.7 / 23.3 | 38.0 / 33.3 | 0.015 / 0.027 | 32.8 / 27.9 |
| 2 | `Bayes-M14-fill-geo` | 51.30 | yes | 27.2 / 24.1 | 39.3 / 38.4 | 0.015 / 0.027 | 32.4 / 28.2 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

_(no Best-renewal models in the evaluation)_
