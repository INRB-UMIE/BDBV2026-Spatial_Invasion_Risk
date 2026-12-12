# Model selection — spatiotemporal

_Generated 2026-12-12T14:31:49+0000_

**Featured Bayesian model (two-stage CV composite, recalibrated log-score axis):** `Bayes-M14-fill-geo-tvrw1`
**Stage 1 (fixed-beta specification):** `Bayes-M14-fill-geo`; **stage 2** compared it with its time-varying forms `Bayes-M14-fill-geo-tvrw1`; the frailty forms `Bayes-M14-fill-geo-tvfrailty`, `Bayes-M14-fill-geo-tvrw1frailty` are a secondary analysis, scored but never candidates
**Best renewal model:** _none cross-validated in this evaluation_
**Headline model:** `Bayes-M14-fill-geo-tvrw1` (the featured model; ensembles and rank-only comparators are not candidates)

## Provenance

| Key | Value |
|---|---|
| Selection evaluation | in-memory (this run's CV) |
| Evaluation path | in-memory |
| Selected on data snapshot | LINELIST_11122026 (processed_at 2026-12-11T12:00:00) |
| Predictions computed on snapshot | LINELIST_11122026 (processed_at 2026-12-11T12:00:00) |
| Horizons pooled | 1, 2 |
| Selection rule | All three axes are computed on the rounds AFTER the ascertainment burn-in (cutoff week index >= 7), and AUC-PR skill is scored WITHIN each forecast date (per-date AUC-PR) rather than on all rounds pooled. Excluding the burn-in is a deliberate choice: in the discovery phase where first cases were confirmed partly reflected where surveillance looked first, so those rounds are kept out of the choice of model. Performance is REPORTED over all rounds. Among methods covering the most horizons (partial-CV methods excluded), drop 'spiky' models whose worst-horizon mean rank-of-truth exceeds 1.5x the field median; among the survivors the winner is the lowest CV COMPOSITE — within each horizon models are ranked by AUC-PR skill (desc), mean rank-of-truth (asc) and log score (asc), the three ranks are summed within horizon and then summed across horizons — with ties broken by higher total AUC-PR skill, then lower total rank-of-truth, then lower log score. Gates fall back to the ungated set if they would leave nothing. Log-score axis: RECALIBRATED (16b prequential delta; INVASION_SELECT_ON_RECAL=TRUE), so the axis measures refinement rather than calibration-in-the-large. |
| Selection basis | per_date_post_burnin |
| Pick under the PREVIOUS rule (pooled AUC-PR, all rounds) | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 14, margin 4) — same pick |
| Log-score axis | recalibrated (INVASION_SELECT_ON_RECAL = TRUE) |
| Post-burn-in rounds with a fitted delta (featured model; the rest score at delta = 1) | h1: 18 of 23; h2: 18 of 23 |
| Pick under RAW axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 10, margin 8) |
| Pick under RECALIBRATED axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 10, margin 8) |
| Axis sensitivity | none — the same model wins on both axes |
| Selection stability (zone bootstrap) | `Bayes-M14-fill-geo-tvrw1` 57%; `Bayes-M14-fill-geo` 22%; `Bayes-M16-fill-geo` 14% — kernel M14-fill 79%, M16-fill 15%, M10-fill 4%, M13c-fill 3% |
| Cross-check (Bayesian) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |
| Cross-check (renewal) | no pipeline pick to compare (family not featured) |
| Cross-check (headline) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |

### Stage 1: fixed-beta Bayesian model leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo` | 55.19 | yes | 32.0 / 23.2 | 36.1 / 39.1 | 0.016 / 0.027 | 42.7 / 28.5 |
| 2 | `Bayes-M10-fill-geo` | 50.71 | yes | 29.2 / 21.5 | 37.8 / 41.0 | 0.016 / 0.027 | 41.9 / 27.6 |
| 3 | `Bayes-M16-fill-geo` | 48.71 | yes | 27.4 / 21.3 | 41.5 / 39.8 | 0.016 / 0.028 | 42.1 / 28.6 |
| 4 | `Bayes-M13c-fill-geo` | 44.69 | yes | 25.6 / 19.1 | 31.9 / 34.9 | 0.017 / 0.029 | 44.4 / 27.6 |
| 5 | `Bayes-M14-fill-med` | 48.77 | yes | 27.3 / 21.4 | 42.1 / 46.5 | 0.016 / 0.028 | 41.9 / 28.2 |
| 6 | `Bayes-M17-fill-geo` | 40.23 | yes | 22.8 / 17.4 | 34.7 / 38.1 | 0.017 / 0.030 | 40.7 / 25.9 |
| 7 | `Bayes-M16-fill-med` | 50.59 | yes | 28.5 / 22.1 | 47.2 / 46.3 | 0.017 / 0.029 | 42.1 / 28.6 |
| 8 | `Bayes-M10-fill-med` | 47.10 | yes | 26.9 / 20.2 | 45.8 / 50.4 | 0.016 / 0.028 | 39.9 / 26.1 |
| 9 | `Bayes-M13c-fill-med` | 40.44 | yes | 23.3 / 17.1 | 39.5 / 44.6 | 0.017 / 0.030 | 41.3 / 25.2 |
| 10 | `Bayes-M4c-geo` | 34.41 | yes | 19.4 / 15.0 | 38.7 / 41.9 | 0.018 / 0.031 | 33.0 / 21.4 |
| 11 | `Bayes-M17-fill-med` | 40.89 | yes | 23.0 / 17.8 | 45.9 / 52.2 | 0.017 / 0.031 | 39.9 / 25.8 |
| 12 | `Bayes-M13-fill-geo` | 29.26 | yes | 16.5 / 12.8 | 40.1 / 44.1 | 0.018 / 0.032 | 35.7 / 22.1 |
| 13 | `Bayes-M4c-med` | 31.30 | yes | 18.0 / 13.3 | 43.2 / 47.2 | 0.018 / 0.031 | 31.4 / 19.7 |
| 14 | `Bayes-M13-fill-med` | 41.12 | yes | 23.0 / 18.1 | 55.0 / 64.6 | 0.019 / 0.033 | 38.8 / 25.6 |
| 15 | `Bayes-M4-geo` | 25.43 | yes | 14.6 / 10.8 | 47.0 / 49.0 | 0.019 / 0.033 | 27.1 / 17.6 |
| 16 | `Bayes-M8-fill-geo` | 23.48 | yes | 13.7 / 9.8 | 47.1 / 49.0 | 0.019 / 0.033 | 31.8 / 17.9 |
| 17 | `Bayes-M4-med` | 30.07 | yes | 17.5 / 12.6 | 62.5 / 70.1 | 0.019 / 0.034 | 28.9 / 18.5 |
| 18 | `Bayes-M8-fill-med` | 29.20 | yes | 17.1 / 12.1 | 61.5 / 69.8 | 0.019 / 0.034 | 32.8 / 19.5 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

### Stage 2: the stage-1 specification and its time-varying forms leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo-tvrw1` | 51.20 | yes | 28.9 / 22.3 | 34.5 / 35.8 | 0.015 / 0.025 | 43.9 / 29.1 |
| 2 | `Bayes-M14-fill-geo` | 55.19 | yes | 32.0 / 23.2 | 36.1 / 39.1 | 0.016 / 0.027 | 42.7 / 28.5 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

_(no Best-renewal models in the evaluation)_
