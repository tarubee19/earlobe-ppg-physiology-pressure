# Reliability-Aware PPG Pulse Arrival Time for Within-Person Blood Pressure Tracking

*Auricle v1.0.1 (PhysioNet), non-clinical cohort · protocol v1.0 frozen before analysis · report date 2026-12-08*

## Summary

Within each person, earlobe pulse arrival time (PAT, ECG R-wave to earlobe PPG upstroke) tracked continuous CNAP blood pressure. Across 40 participants and 2,516 30-s windows, a 10 ms shorter earlobe PAT went with **3.2 mmHg higher SBP** (95 % CI 2.3–4.1; Holm p = 3 × 10⁻¹¹). After adjusting for heart rate and physiological phase, the slope was 2.2 mmHg per 10 ms (CI 0.9–3.7). The association with DBP was weaker (0.8 mmHg per 10 ms, CI 0.2–1.4).

The slope held up in every check:

- it stayed between 3.0 and 3.5 mmHg per 10 ms when any one participant was left out;
- it held within resting windows alone;
- it held across quality thresholds, window lengths, BP lags and a foot-based timing definition.

The between-person slope was null: a person's average PAT says nothing about their average BP, so any PAT tracker needs per-person calibration.

Three things did not hold:

- **Quality-aware estimation added nothing.** At 1 kHz with clean recordings, timing noise was already about 2 ms, and keeping the best-quality windows did no better than dropping windows at random.
- **Earlobe PAT did not improve held-out prediction.** In leave-one-participant-out tests it did not significantly beat a heart-rate + phase baseline for predicting ΔSBP. Finger PAT did.
- **The ear–finger timing difference carried no BP information.**

This is a relative-tracking result in healthy adults. It is not cuffless BP estimation, and it is not evidence about an earlobe cuff.

## 1. Objective and motivation

An earlobe-worn BP monitor needs earlobe pulse signals that follow BP changes within a person. Pulse arrival time is the most widely studied timing surrogate. This study asks:

1. Does within-person variation in earlobe PAT correspond to within-person BP variation?
2. Does signal-quality-aware estimation make that association more reliable?

The work is a complementary physiological and signal-processing analysis. It does not test an earlobe cuff.

**PAT is not pulse transit time.** PAT = pre-ejection period (PEP) + vascular transit time. PEP changes with contractility, heart rate and sympathetic tone, so part of any PAT–BP association can come from cardiac timing rather than arterial stiffness. Sensor placement and device processing delays add further, fixed offsets.

## 2. Dataset and cohort

Auricle v1.0.1 is a single synchronous BIOPAC acquisition at 1 kHz. It holds ECG (modified lead I), earlobe PPG (Nonin transmissive clip, left earlobe), finger PPG and CNAP beat-to-beat BP, plus activity annotations for rest, Valsalva, breath hold, exercise and cold pressor.

Cohort selection:

- The non-clinical cohort has 79 records.
- Records with no pulsatile ear PPG were excluded beforehand: 6 records, including all records of participants 5 and 23. This left 73 records from 40 participants.
- Two records have no activity channel (D12), leaving **71 records, 40 participants, 185,375 ECG beats**.
- Of the 30-s windows, **2,784** met the CNAP criteria (≥ 80 % calibrated updates, ≥ 15 updates).

Licence: ODC-By 1.0. Only derived beat-level feature tables are redistributed here.

## 3. Frozen hypotheses (docs/protocol_v1.md)

| ID | Hypothesis | Pre-specified support rule |
|---|---|---|
| H1 | Ear PAT varies within person across states | within-person SD ≥ 10 ms in ≥ 50 % of participants **and** a Holm-significant phase effect |
| H2 | Within-person PAT changes relate to BP | negative within-person slope, Holm p < 0.05, CI excludes 0 |
| H3 | Quality-aware estimation improves timing reliability | ≥ 20 % reduction of within-window MAD vs all-beat median, CI excludes 0 |
| H4 | Association persists after HR and phase | adjusted slope keeps sign, CI excludes 0 |
| H5 | Generalises to unseen participants | PAT+HR+phase beats HR+phase in held-out MSE, participant-bootstrap CI excludes 0 |

## 4. Methods

**Timing extraction (Phase 1).**

- R-peaks were detected on the 5–30 Hz ECG.
- PPG was band-passed with a zero-phase 0.5–15 Hz filter, which adds no delay.
- **PAT** was taken from the R-peak to the maximum PPG upslope, searched 80 ms to min(600 ear / 700 finger, RR − 50) ms after the R-peak.
- An intersecting-tangent foot was also stored, as a sensitivity definition.

A beat was valid if all of the following held:

- correlation ≥ 0.85 with a rolling 31-beat template;
- amplitude 0.4–2.5 × the rolling median;
- RR within 0.8–1.25 × the rolling median;
- ECG amplitude 0.5–2 × the rolling median;
- PAT within ± 60 ms of the rolling median.

**Polarity fix (D11).** A per-record polarity heuristic inverted the ear channel in 12 records. This was found in extraction QC before any BP association was computed. Polarity was fixed to the device polarity and the data re-extracted. The pre-set acceptance check passed: 70/71 records had a plausible median ear PAT, and all previously inverted records fell to 208–328 ms.

**Association (Phase 2).**

- **Windows:** non-overlapping 30-s windows with ≥ 20 valid beats. Window PAT is the median of valid beats (estimator B), and window BP is the median of calibrated CNAP updates.
- **Model:** `BP ~ PAT_within + PAT_between + (1 + PAT_within | participant)`, fitted by REML. PAT_within is the window PAT minus the participant mean, so the within- and between-person slopes are estimated separately.
- **Uncertainty:** participant-bootstrap CIs of the fixed-effects slope (2,000 resamples).
- **Multiple testing:** Holm correction over the six primary models (ear, finger and ΔPAT, each × SBP and DBP).
- **Adjusted slopes:** participant-demeaned regression on PAT, HR and phase indicators, with a participant bootstrap.
- **Units:** all slopes are mmHg per 10 ms.

**Reliability-aware comparison (Phase 3).** Four window estimators were compared:

- **A:** median of all detected beats;
- **B:** median of valid beats;
- **C:** quality-weighted median;
- **D:** B plus abstention (the window is dropped if < 50 % of beats are valid).

They were compared on a common window set. Matched-coverage abstention (D9) kept the 100/75/50 % of windows with the highest valid-beat fraction and compared the slope's t statistic with random removal of the same number of windows (200 draws).

**Generalisation (Phase 4).**

- **Leave-one-participant-out:** ΔSBP relative to each record's first rest window was predicted from ΔPAT, ΔHR and phase indicators. Coefficients came only from the other participants. No thresholds or models were tuned on held-out data.
- **Baselines:** zero change, HR, phase, and HR + phase.
- **Sensitivity:** template threshold, PAT outlier limit, foot-based PAT, 15/60-s windows, ± 5 s BP lag, and simulated synchronisation jitter (10 and 30 ms per beat, plus a per-record ear offset).
- **Influence:** leave-one-participant-out refits, and dropping the 5 most influential participants.

**Verification.** `scripts/verify_results.py` recomputes the six fixed-effects slopes, the Holm adjustment and the participant counts with plain numpy. All checks pass (`results/verification.csv`).

## 5. Feasibility results (Phase 0 and Phase 1)

| Gate | Criterion | Result | |
|---|---|---|---|
| G1 | four signals, one 1 kHz acquisition | all 107 records | pass |
| G2 | within-person SBP SD ≥ 8 mmHg in ≥ 30 participants | 37 / 40 (median SD 12.5 mmHg) | pass |
| G3 | ≥ 25 participants with CPT baseline/stimulus/recovery | 29 | pass |
| G4 | ≥ 30 participants with ≥ 30 usable ear windows | 36 | pass |
| G5 | same, finger | 38 | pass |
| G6 | median within-window PAT MAD ≤ 15 ms | ear 4 ms, finger 4 ms | pass |

**Beat detection.**

- ECG heart rate agreed with the CNAP heart rate to a median of 3.7 bpm per record.
- Two records disagreed by more than 30 bpm. Their beats are mostly rejected by the validity rules.
- Valid-beat fraction per participant: median 91 % (ear) and 92 % (finger).

**Timing precision.** Split-half (odd vs even valid beats) SD of the window estimate was 1.9 ms for the ear and 1.3 ms for the finger, with split-half reliability above 0.998.

**BP alignment.** ECG, PPG and CNAP come from one acquisition clock. The CNAP lag is explored at ± 5 s below.

**Sensor delay.**

- Median PAT was 273 ms for the ear and 274 ms for the finger. The earlobe is much closer to the heart, so this near-equality means the ear sensor adds a fixed processing delay of tens of milliseconds.
- That delay is uncorrected. It cancels in within-person slopes. It makes the absolute ear PAT, and the ear–finger difference, physiologically uninterpretable.

## 6. Results

### H1: earlobe PAT varies within person (supported)

- The within-person SD of window ear PAT had a median of 15.1 ms. 35 of 40 participants (87.5 %) were at ≥ 10 ms.
- Phase effects relative to rest were all Holm-significant (p_holm ≤ 0.024) except cold-pressor stimulus (+1.3 ms, p_holm 0.20):
  - post-exercise −30.1 ms;
  - breath hold +6.5 ms;
  - CPT baseline +6.2 ms;
  - CPT recovery +6.0 ms;
  - Valsalva +5.5 ms.
- The cold-pressor stimulus itself barely moved PAT, consistent with its small average SBP rise.

![Phase response](../figures/fig3_phase_response.png)

### H2: within-person PAT–BP association (supported for ear and finger PAT; not for ΔPAT)

| Predictor | Outcome | Within-person slope (mmHg / 10 ms) | 95 % CI (model) | Participant-bootstrap CI (FE) | p_Holm | Between-person slope (p) | Participants with negative ρ |
|---|---|---|---|---|---|---|---|
| Ear PAT | SBP | **−3.19** | −4.10 to −2.28 | −4.32 to −1.85 | 3 × 10⁻¹¹ | −0.54 (0.45) | 33/40, median ρ −0.41 |
| Ear PAT | DBP | **−0.80** | −1.37 to −0.22 | −1.58 to −0.61 | 0.020 | 0.10 (0.83) | 29/40 |
| Finger PAT | SBP | **−4.26** | −5.28 to −3.24 | −5.78 to −3.77 | 2 × 10⁻¹⁵ | −2.70 (0.025) | 37/40, median ρ −0.45 |
| Finger PAT | DBP | **−1.23** | −2.01 to −0.45 | −2.70 to −1.03 | 0.008 | −1.25 (0.12) | 29/40 |
| Ear − finger ΔPAT | SBP | 1.66 | −0.56 to 3.88 | −1.33 to 2.43 | 0.28 | 0.42 (0.60) | 16/40 |
| Ear − finger ΔPAT | DBP | 1.03 | −0.37 to 2.43 | −0.94 to 1.91 | 0.28 | 0.72 (0.16) | 18/40 |

Windows used: 2,516 (ear), 2,600 (finger) and 2,433 (ΔPAT), always from 40 participants; per participant, a median of 78 windows (range 31–100). Inference is at the participant level: beats are never treated as independent units.

![Within-person association](../figures/fig1_within_person_pat_sbp.png)

**Interpretation.**

- **Within person:** a shorter PAT went with higher BP for most participants.
- **Between person:** the earlobe slope is null. Absolute ear PAT does not rank people by BP, so a per-person reference is required.
- **By phase:** the earlobe association is not driven only by the large post-exercise change. Within rest windows alone it was −2.64 mmHg per 10 ms (bootstrap CI −4.09 to −1.28). During the cold-pressor stimulus it was −2.74 (−6.05 to −0.05). The baseline and recovery windows (44 and 57 windows) were too few for a precise slope.

### H4: association after HR and phase (supported)

| Predictor | SBP slope (CI) | DBP slope (CI) |
|---|---|---|
| Ear PAT | −2.23 (−3.73 to −0.92) | −0.79 (−1.41 to −0.10) |
| Finger PAT | −4.58 (−5.93 to −3.22) | −1.83 (−3.13 to −0.78) |
| ΔPAT | 0.60 (−1.13 to 2.47) | 0.39 (−0.84 to 1.96) |

After adjustment, about 70 % of the earlobe SBP slope remains, so heart rate and phase account for part but not all of it. PEP is not measured, so a PEP contribution cannot be excluded.

![Slope forest](../figures/fig2_slope_forest.png)

### H3: reliability-aware estimation (not supported)

**Timing stability on the common window set.**

- The within-window MAD of the filtered median (B) was 0.6 % lower than all-beat estimation (A) for the ear (CI 0.0–1.4 %), and 0.3 % lower for the finger.
- The weighted median (C) differed by ≤ 0.3 %.
- These are far below the 20 % criterion.
- Within-person slopes differed by ≤ 0.01 mmHg per 10 ms between estimators (all CIs include 0).

**Abstention.** It dropped 1.2 % of ear windows, and no participants.

**Matched coverage.** Keeping the 75 % or 50 % of windows with the highest valid-beat fraction gave an ear-PAT |t| no larger than random removal: 18.6 vs 18.7 at 75 %, and 11.9 vs 15.1 at 50 %. The same held for the finger.

**Reason.** These are clean 1 kHz laboratory recordings with about 2 ms timing noise and > 90 % valid beats, so there is little error for quality-awareness to remove. The finding is specific to this setting and should not be generalised to wearable or ambulatory data.

**Exploratory observation (not a hypothesis test).** For ΔPAT, the quality-ranked windows did give a larger |t| than random removal (3.8 vs a 0.6–3.5 random range at 75 %). The primary ΔPAT association is null, so this is not interpreted.

![Quality and LOPO](../figures/fig4_quality_and_lopo.png)

### H5: generalisation to unseen participants (not supported for ear PAT; supported for the finger comparator)

Leave-one-participant-out prediction of ΔSBP, on 2,447 windows and 40 held-out participants:

| Model | Ear RMSE (mmHg) | Finger RMSE (mmHg) | Median within-person r (ear) |
|---|---|---|---|
| Zero change | 17.3 | 17.2 | – |
| HR | 16.8 | 16.5 | 0.28 |
| Phase | 16.5 | 16.3 | 0.27 |
| HR + phase | 16.5 | 16.1 | 0.34 |
| PAT | 15.6 | 14.8 | 0.53 |
| PAT + HR + phase | 15.6 | 14.8 | 0.49 |

Held-out MSE reduction from adding PAT to HR + phase (participant bootstrap):

- **ear:** 16.6 mmHg² (CI −6.9 to 41.8), so **H5 is not met**;
- **finger:** 34.0 mmHg² (CI 7.0 to 63.3), met.

Earlobe PAT alone cut RMSE by 1.6 mmHg relative to zero change. That is modest, and an error of about 16 mmHg is far from any accuracy standard.

### Robustness

Ear PAT–SBP within-person slope under each check:

- primary: −3.19;
- template r ≥ 0.70 / 0.90: −3.13 / −3.24;
- PAT outlier limit 30 / 100 ms: −3.21 / −3.18;
- foot-based PAT: −3.93;
- 15-s / 60-s windows: −3.36 / −3.18;
- BP lag −5 / +5 s: −3.16 / −3.27;
- simulated sync jitter 10 / 30 ms: −2.97 / −1.84.

All CIs exclude 0. Synchronisation error of the order of 30 ms would attenuate the slope by about 40 %. The single-clock acquisition makes such errors unlikely here, but they matter for multi-device wearables.

**Influence.**

- Leave-one-participant-out fixed-effects slope range: −3.48 to −2.90.
- Without the 5 most influential participants: −3.32.

No single participant drives the result.

![Sensitivity](../figures/fig5_sensitivity.png)

## 7. Limitations

- **PAT includes PEP.** The association cannot be attributed to arterial transit alone. Adjusting for HR is only a partial proxy for PEP.
- **Uncorrected ear sensor delay.** Absolute ear PAT and the ear–finger difference are not physiological transit-time measures.
- **Population and setting.** Healthy non-clinical volunteers, seated laboratory recordings and a 1 kHz research acquisition. The finding that quality-awareness doesn't help may not hold in wearable data.
- **BP reference.** CNAP is itself a finger-cuff estimate, calibrated intermittently; the analysis used calibrated updates only.
- **Window BP range.** Much of the within-person BP range comes from post-exercise windows. The rest-only slope confirms the association but is less precise.
- **Per-person calibration needed.** The between-person slope is null, so PAT cannot give absolute BP without a per-person reference.
- **No clinical or device claims.** No BP-accuracy claims are made against any standard, and nothing here validates an earlobe cuff mechanism.
- **Deviations.** D4–D12 are documented in `docs/decision_log.md`, including the polarity fix (D11), which was made before any BP association was computed.

## 8. Conclusion

In 40 healthy adults, earlobe ECG-referenced PAT tracked within-person changes in continuous BP:

- about −3.2 mmHg SBP per 10 ms, and −0.8 mmHg DBP per 10 ms;
- robust to analysis choices and partly independent of heart rate and phase.

But the association does not transfer across people, and it did not significantly improve held-out ΔSBP prediction beyond heart rate and phase. The finger comparator did both somewhat better.

Signal-quality-aware estimation brought no benefit in these high-quality recordings.

For earlobe BP sensing, earlobe pulse timing carries usable within-person trend information. Any earlobe method needs per-person calibration, and should be judged on held-out participants against HR and activity baselines.

## Reproducibility

```
pip install -r requirements.txt
make test verify                 # 10 unit tests; independent recomputation
make exp3                        # Phases 0b–4 from data_derived/ (~2.5 min), run from the repository root
make figures
```

- **Raw extraction:** `colab/run_extract_timing.sh` (Colab CPU, about 10 minutes for the 73-record download and extraction).
- **Audit trail:** `protocol/protocol_v1.md` (frozen) and `protocol/decision_log.md` (D1–D13).
