# Protocol v1.0 (frozen before any timing–BP analysis)

**Interpretation note.** PAT (ECG R-wave to peripheral PPG arrival) contains the pre-ejection period (PEP) in addition to vascular transit time, so it is not equivalent to pulse transit time; PEP, heart rate, vascular tone and sensor placement all move it.

**Question.** Does within-person variation in PPG-derived pulse arrival timing track within-person BP, and does signal-quality-aware estimation make that association more reliable? Relative BP tracking only; no claim of cuffless BP estimation, calibration-free accuracy or clinical use.

**Data.** Auricle v1.0.1 (PhysioNet), non-clinical cohort, 1 kHz: ECG, earlobe PPG (Nonin), finger PPG, CNAP beat-to-beat SBP/DBP. Records with no pulsatile ear PPG (15 records, participants 5 and 23 entirely) are excluded: 73 records, 40 participants (`inputs/records_to_process.txt`).

## Phase 0: feasibility (part a done from existing tables; part b after extraction)

Go/no-go criteria, all required, fixed now:

| # | Criterion | Part | Threshold |
|---|---|---|---|
| G1 | All four signals present at 1 kHz in one synchronous acquisition | a | all usable records |
| G2 | Within-participant SBP variation | a | within-participant SD of 30-s-window SBP ≥ 8 mmHg in ≥ 30 participants |
| G3 | Cold pressor coverage | a | ≥ 25 participants with baseline, stimulus and recovery SBP |
| G4 | Ear PAT is extractable and plausible | b | ≥ 30 participants with ≥ 30 windows holding ≥ 20 valid ear beats |
| G5 | Finger PAT extractable | b | same, for finger |
| G6 | Timing noise small relative to the expected signal | b | median within-window PAT MAD (valid beats) ≤ 15 ms |

Failing G1–G6 means stop before BP modelling and report the audit only. Synchronisation: one BIOPAC acquisition, so inter-channel timing is set by the 1 kHz clock (≤ 1 ms). Fixed sensor delays (e.g. the Nonin processing delay) are not corrected; they are constant per site and cancel in within-person slopes but are part of the absolute PAT and the ear–finger difference.

## Phase 1: timing extraction (`src/auricle_pat/extract.py`)

- R-peaks: 5–30 Hz band-pass, polarity-corrected, peak spacing ≥ 300 ms.
- PPG: zero-phase 0.5–15 Hz; polarity by the skew of the first derivative.
- **PAT** = R-peak to maximum PPG upslope, searched in [80 ms, min(600 ear / 700 finger, RR − 50) ms].
- **Inter-site difference ΔPAT = PAT_ear − PAT_finger** (a positive value means the earlobe pulse arrives later).
- HR from RR. Per site and beat: template correlation (rolling median of 31 beats, 600-ms upslope-aligned segment), amplitude ratio to the rolling median, and ECG amplitude and RR consistency.
- **Valid beat:** template r ≥ 0.85, amplitude ratio in [0.4, 2.5], RR within [0.8, 1.25] × rolling median, ECG amplitude ratio in [0.5, 2.0], PAT within ±60 ms of its rolling median.

## Phase 2: timing–BP association

- **Unit:** 30-s windows (non-overlapping). A window needs ≥ 80 % calibrated CNAP coverage and ≥ 15 BP updates (BP = median of calibrated updates), and ≥ 20 valid beats at the site(s) used. Window BP is the CNAP median with no lag (lags ±5 s are sensitivity analyses).
- **Phases:** rest; cold-pressor baseline (60 s before onset), stimulus, recovery (60 s after offset); other maneuvers by name.
- **Primary models** (six, Holm-corrected as one family): outcome SBP or DBP; predictor earlobe PAT, finger PAT, or ΔPAT. Linear mixed model `BP ~ PAT_within + PAT_between + (1 + PAT_within | participant)` with `PAT_within` = window PAT minus the participant mean, `PAT_between` = participant mean. The primary estimate is the **within-person slope** (mmHg per 10 ms). CIs by participant bootstrap (2,000 resamples) alongside the model SEs.
- Secondary: per-phase slopes, HR-adjusted slopes, within-person Spearman correlations per participant (distribution reported).

## Phase 3: quality-aware comparison (same windows, same models)

Estimators of window PAT: **A** all detected beats (median); **B** quality-filtered (valid beats only); **C** quality-weighted (weighted median, weight = max(0, (r − 0.5)/0.5) × indicator of RR/ECG consistency); **D** abstention (B, but a window is dropped if it has < 20 valid beats or < 50 % of detected beats valid; coverage reported). Compared on: timing stability (within-window MAD), within-person slope and its SE, the share of windows retained, participants retained. Comparisons on the common window set are primary (A, B, C evaluated on the windows D keeps), so differences are not driven by coverage.

## Phase 4: generalisation and robustness

- **Held-out participants:** leave-one-participant-out. Per participant, ΔBP (window BP minus the participant's first valid rest window) predicted from ΔPAT using a slope fitted on the other participants. Metrics: RMSE and R² on held-out windows, plus the within-participant correlation. Baselines: HR-only (ΔHR), phase-only (activity indicators), HR + phase, zero-change, and PAT + HR + phase.
- Sensitivity: template threshold (0.70, 0.85, 0.90), upslope search limits, window length (15, 60 s), BP lag (±5 s), simulated synchronisation jitter (±10 ms and ±30 ms on the ear–finger offset).
- Influence: leave-one-participant-out refits (range of the primary slope) and results without the 5 most influential participants.
- **Between- vs within-person:** every primary model reports both slopes; the between-person slope is never described as tracking.

## Hypotheses and decision rules

| ID | Hypothesis | Supported if |
|---|---|---|
| H1 | Ear PAT varies within person across states | within-person SD ≥ 10 ms in ≥ 50 % of participants and a phase effect with Holm p < 0.05 |
| H2 | Within-person PAT changes relate to within-person BP | primary slope negative, Holm p < 0.05 and CI excludes 0 |
| H3 | Quality-aware estimation improves timing reliability | B, C or D reduce median within-window MAD vs A by ≥ 20 % (CI excludes 0) |
| H4 | Association persists after HR and phase | the HR + phase adjusted slope keeps its sign, CI excludes 0 |
| H5 | Generalises to unseen participants | PAT+HR+phase beats HR+phase in held-out RMSE (participant-bootstrap CI of the difference excludes 0) |

Results are reported as found; unsupported hypotheses are reported as unsupported. Any later deviation is recorded in `docs/decision_log.md` with its reason.
