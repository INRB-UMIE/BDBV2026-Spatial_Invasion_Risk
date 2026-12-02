# Model selection — spatiotemporal

_Generated 2026-12-02T13:37:16+0000_

**Featured Bayesian model (two-stage CV composite, recalibrated log-score axis):** `Bayes-M14-fill-geo-tvrw1`
**Stage 1 (fixed-beta specification):** `Bayes-M14-fill-geo`; **stage 2** compared it with its time-varying forms `Bayes-M14-fill-geo-tvrw1`; the frailty forms `Bayes-M14-fill-geo-tvfrailty`, `Bayes-M14-fill-geo-tvrw1frailty` are a secondary analysis, scored but never candidates
**Best renewal model:** _none cross-validated in this evaluation_
**Headline model:** `Bayes-M14-fill-geo-tvrw1` (the featured model; ensembles and rank-only comparators are not candidates)

## Provenance

| Key | Value |
|---|---|
| Selection evaluation | in-memory (this run's CV) |
| Evaluation path | in-memory |
| Selected on data snapshot | LINELIST_01122026 (processed_at 2026-12-01T12:00:00) |
| Predictions computed on snapshot | LINELIST_01122026 (processed_at 2026-12-01T12:00:00) |
| Horizons pooled | 1, 2 |
| Selection rule | All three axes are computed on the rounds AFTER the ascertainment burn-in (cutoff week index >= 7), and AUC-PR skill is scored WITHIN each forecast date (per-date AUC-PR) rather than on all rounds pooled. Excluding the burn-in is a deliberate choice: in the discovery phase where first cases were confirmed partly reflected where surveillance looked first, so those rounds are kept out of the choice of model. Performance is REPORTED over all rounds. Among methods covering the most horizons (partial-CV methods excluded), drop 'spiky' models whose worst-horizon mean rank-of-truth exceeds 1.5x the field median; among the survivors the winner is the lowest CV COMPOSITE — within each horizon models are ranked by AUC-PR skill (desc), mean rank-of-truth (asc) and log score (asc), the three ranks are summed within horizon and then summed across horizons — with ties broken by higher total AUC-PR skill, then lower total rank-of-truth, then lower log score. Gates fall back to the ungated set if they would leave nothing. Log-score axis: RECALIBRATED (16b prequential delta; INVASION_SELECT_ON_RECAL=TRUE), so the axis measures refinement rather than calibration-in-the-large. |
| Selection basis | per_date_post_burnin |
| Pick under the PREVIOUS rule (pooled AUC-PR, all rounds) | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 13, margin 4) — same pick |
| Log-score axis | recalibrated (INVASION_SELECT_ON_RECAL = TRUE) |
| Post-burn-in rounds with a fitted delta (featured model; the rest score at delta = 1) | h1: 16 of 21; h2: 16 of 21 |
| Pick under RAW axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 12, margin 8) |
| Pick under RECALIBRATED axis | `Bayes-M14-fill-geo-tvrw1` (kernel M14-fill, form rw1; stage 1 `Bayes-M14-fill-geo`: composite 12, margin 8) |
| Axis sensitivity | none — the same model wins on both axes |
| Selection stability (zone bootstrap) | `Bayes-M14-fill-geo-tvrw1` 72%; `Bayes-M16-fill-geo` 15%; `Bayes-M10-fill-geo` 6% — kernel M14-fill 76%, M16-fill 17%, M10-fill 6%, M13c-fill 2% |
| Cross-check (Bayesian) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |
| Cross-check (renewal) | no pipeline pick to compare (family not featured) |
| Cross-check (headline) | OK — matches pipeline pick `Bayes-M14-fill-geo-tvrw1` |

### Stage 1: fixed-beta Bayesian model leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo` | 59.34 | yes | 35.0 / 24.4 | 45.8 / 44.6 | 0.016 / 0.027 | 50.6 / 31.9 |
| 2 | `Bayes-M10-fill-geo` | 55.03 | yes | 32.3 / 22.7 | 47.8 / 47.2 | 0.016 / 0.027 | 46.2 / 29.8 |
| 3 | `Bayes-M16-fill-geo` | 48.87 | yes | 28.1 / 20.7 | 44.4 / 43.4 | 0.017 / 0.029 | 45.9 / 29.0 |
| 4 | `Bayes-M13c-fill-geo` | 48.36 | yes | 28.4 / 19.9 | 40.7 / 40.6 | 0.017 / 0.029 | 50.5 / 29.8 |
| 5 | `Bayes-M14-fill-med` | 57.09 | yes | 33.6 / 23.5 | 57.3 / 57.5 | 0.017 / 0.028 | 50.2 / 31.4 |
| 6 | `Bayes-M16-fill-med` | 52.83 | yes | 31.1 / 21.7 | 53.6 / 54.2 | 0.017 / 0.029 | 48.3 / 30.4 |
| 7 | `Bayes-M17-fill-geo` | 42.66 | yes | 24.1 / 18.5 | 44.3 / 44.3 | 0.017 / 0.030 | 47.5 / 28.6 |
| 8 | `Bayes-M10-fill-med` | 52.89 | yes | 30.7 / 22.2 | 61.8 / 62.4 | 0.017 / 0.028 | 44.6 / 29.0 |
| 9 | `Bayes-M13c-fill-med` | 42.90 | yes | 24.9 / 18.0 | 51.7 / 52.9 | 0.018 / 0.030 | 47.2 / 28.8 |
| 10 | `Bayes-M4c-geo` | 36.00 | yes | 20.5 / 15.5 | 48.9 / 47.5 | 0.018 / 0.031 | 34.1 / 23.9 |
| 11 | `Bayes-M13-fill-geo` | 30.45 | yes | 17.5 / 12.9 | 49.1 / 49.2 | 0.018 / 0.031 | 43.6 / 25.0 |
| 12 | `Bayes-M17-fill-med` | 43.35 | yes | 24.8 / 18.5 | 61.4 / 62.7 | 0.018 / 0.031 | 44.6 / 28.7 |
| 13 | `Bayes-M4c-med` | 31.58 | yes | 18.1 / 13.5 | 55.3 / 55.4 | 0.018 / 0.031 | 33.5 / 21.8 |
| 14 | `Bayes-M13-fill-med` | 45.74 | yes | 27.6 / 18.1 | 72.3 / 74.1 | 0.019 / 0.032 | 46.2 / 27.9 |
| 15 | `Bayes-M4-geo` | 24.15 | yes | 13.7 / 10.5 | 55.1 / 54.5 | 0.019 / 0.032 | 26.2 / 19.0 |
| 16 | `Bayes-M8-fill-geo` | 23.08 | yes | 13.2 / 9.9 | 55.6 / 55.1 | 0.019 / 0.032 | 33.2 / 20.6 |
| 17 | `Bayes-M4-med` | 31.61 | yes | 18.7 / 12.9 | 78.3 / 79.7 | 0.019 / 0.033 | 33.0 / 21.1 |
| 18 | `Bayes-M8-fill-med` | 29.72 | yes | 16.8 / 12.9 | 78.6 / 79.7 | 0.019 / 0.034 | 37.6 / 23.0 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

### Stage 2: the stage-1 specification and its time-varying forms leaderboard (non-spiky, by CV composite; LOWER composite = better)

| Rank | Model | AUC-PR skill (Σ) | Non-spiky | AUC-PR skill (h1/2) | Rank-of-truth (h1/2) | Log score, recalibrated (h1/2) | Per-date AUC-PR skill, ALL rounds — as reported (h1/2) |
|---|---|---|---|---|---|---|---|
| 1 | `Bayes-M14-fill-geo-tvrw1` | 59.85 | yes | 35.5 / 24.4 | 43.8 / 42.9 | 0.015 / 0.026 | 50.9 / 32.0 |
| 2 | `Bayes-M14-fill-geo` | 59.34 | yes | 35.0 / 24.4 | 45.8 / 44.6 | 0.016 / 0.027 | 50.6 / 31.9 |

_AUC-PR skill, rank-of-truth and log score are the SELECTION axes: per-date AUC-PR, post-burn-in rounds (the burn-in is kept out of the choice deliberately). The last column is the same per-date AUC-PR skill over ALL rounds, the value the figures report._

_(no Best-renewal models in the evaluation)_
