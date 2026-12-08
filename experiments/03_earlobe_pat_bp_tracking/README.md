# Experiment 3: Earlobe Pulse Arrival Time for Within-Person BP Trend Tracking

[← Experiment 2](../02_contact_pressure_ppg_response/README.md) · [Portfolio overview](../../README.md) · **[Full report (PDF)](report/pat_bp_tracking_report.pdf)**

**Research question.** Does within-person variation in ECG-to-earlobe-PPG pulse arrival time (PAT) track within-person variation in continuous blood pressure? Does signal-quality-aware estimation make the association more reliable?

**Answer.**
- **Within each person, yes.** A 10 ms shorter earlobe PAT went with **3.2 mmHg higher SBP** (95 % CI 2.3–4.1, Holm p = 3 × 10⁻¹¹), and the slope was robust to every sensitivity analysis.
- **Across people, no.** The between-person slope was null, so absolute PAT needs per-person calibration.
- **On new participants, not shown.** For held-out participants, earlobe PAT did not significantly improve ΔSBP prediction beyond heart rate and activity phase.
- **Quality-aware estimation gave no measurable gain** on these clean laboratory recordings.

![Within-person PAT vs SBP](figures/fig1_within_person_pat_sbp.png)

## What PAT measures

PAT runs from the ECG R-wave to the arrival of the pulse at the PPG sensor. It is **not** pure pulse transit time (PTT): it also contains the **pre-ejection period (PEP)**, which changes with contractility and heart rate. In this dataset it also contains a fixed processing delay in the earlobe sensor. See [`docs/figures/pat_schematic.png`](../../docs/figures/pat_schematic.png).

## Frozen hypotheses and outcomes

The protocol was frozen before any timing–BP analysis: [`protocol/protocol_v1.md`](protocol/protocol_v1.md). Deviations D1–D13 are in [`protocol/decision_log.md`](protocol/decision_log.md).

| ID | Hypothesis | Outcome |
|---|---|---|
| H1 | Ear PAT varies within person across states | **Supported.** Within-person SD median 15.1 ms (≥ 10 ms in 35/40); phase effects Holm-significant |
| H2 | Within-person PAT changes relate to BP | **Supported** for ear and finger PAT (SBP and DBP); ear − finger ΔPAT null |
| H3 | Quality-aware estimation improves timing reliability (≥ 20 % less within-window MAD) | **Not supported.** 0.6 % reduction; abstention no better than random removal at matched coverage |
| H4 | Association persists after HR and phase | **Supported.** Ear SBP slope −2.23 (−3.73 to −0.92) mmHg / 10 ms |
| H5 | PAT + HR + phase beats HR + phase for held-out participants | **Not supported for ear PAT** (MSE gain 16.6, CI −6.9 to 41.8 mmHg²); supported for the finger comparator |

## Data

- **Dataset:** [Auricle v1.0.1](https://physionet.org/content/auricle/1.0.1/) (PhysioNet, ODC-By 1.0), non-clinical cohort. ECG, earlobe PPG, finger PPG and CNAP were recorded in one 1 kHz acquisition.
- **Sample:** 71 records, 40 participants, 185,375 ECG beats and 2,784 BP-eligible 30-s windows.
- **In this repo:** [`data_derived/`](data_derived/) holds the beat-level timing, quality, CNAP-update and activity-segment tables (11 MB, no raw waveforms). [`colab/`](colab/) re-creates them from PhysioNet in about 10 minutes on a CPU runtime.

## Methods

**Beat timing.**
- R-peaks from the 5–30 Hz ECG.
- Zero-phase 0.5–15 Hz PPG filtering, which adds no delay.
- PAT taken at the maximum PPG upslope. An intersecting-tangent foot is stored for a sensitivity analysis.
- Each beat is checked for template correlation, amplitude, RR interval, ECG amplitude and PAT outliers.

**Feasibility (Phase 1).**
- ECG heart rate agreed with CNAP heart rate to a median of 3.7 bpm per record.
- 91 % of ear beats and 92 % of finger beats were valid.
- Split-half timing precision was 1.9 ms (ear) and 1.3 ms (finger).
- All six go/no-go gates passed.

**Association (Phase 2).**
- Model: `BP ~ PAT_within + PAT_between + (1 + PAT_within | participant)` on 30-s windows.
- Participant-bootstrap CIs, and Holm correction over six primary models.
- HR- and phase-adjusted fixed-effects slopes.

**Reliability-aware comparison (Phase 3).** Four window estimators were compared on a common window set: all beats, quality-filtered, quality-weighted, and abstention. Abstention was also compared against random window removal at matched coverage.

**Generalisation and robustness (Phase 4).**
- Leave-one-participant-out ΔSBP prediction against zero-change, HR, phase and HR + phase baselines. There is no participant leakage and no tuning on held-out data.
- Sensitivity to quality thresholds, the timing definition, window length, BP lag and simulated synchronisation jitter.
- Participant influence.

## Results

| Predictor → outcome | Within-person slope (mmHg / 10 ms) | 95 % CI | p_Holm | Between-person slope (p) |
|---|---|---|---|---|
| **Ear PAT → SBP** | **−3.19** | −4.10 to −2.28 | 3 × 10⁻¹¹ | −0.54 (0.45) |
| Ear PAT → DBP | −0.80 | −1.37 to −0.22 | 0.020 | 0.10 (0.83) |
| Finger PAT → SBP | −4.26 | −5.28 to −3.24 | 2 × 10⁻¹⁵ | −2.70 (0.025) |
| Finger PAT → DBP | −1.23 | −2.01 to −0.45 | 0.008 | −1.25 (0.12) |
| Ear − finger ΔPAT → SBP | 1.66 | −0.56 to 3.88 | 0.28 | 0.42 (0.60) |
| Ear − finger ΔPAT → DBP | 1.03 | −0.37 to 2.43 | 0.28 | 0.72 (0.16) |

**Robustness of the ear SBP slope.**
- 33/40 participants have a negative within-person correlation.
- Leaving out any one participant gives a fixed-effects slope between −3.48 and −2.90.
- Within resting windows only, the slope is −2.64 (−4.09 to −1.28).
- Across sensitivity analyses it ranges from −3.93 to −1.84. The lower value comes from 30 ms of simulated synchronisation jitter.

**Held-out ΔSBP error (RMSE, earlobe).**
- Zero change: 17.3 mmHg.
- HR + phase: 16.5 mmHg.
- PAT + HR + phase: 15.6 mmHg.
- The PAT gain over HR + phase is not significant.

| Figure | Content |
|---|---|
| [fig1](figures/fig1_within_person_pat_sbp.png) | Within-person PAT vs SBP, ear and finger |
| [fig2](figures/fig2_slope_forest.png) | All primary and adjusted slopes |
| [fig3](figures/fig3_phase_response.png) | PAT and SBP by physiological phase |
| [fig4](figures/fig4_quality_and_lopo.png) | Matched-coverage abstention; leave-one-participant-out RMSE |
| [fig5](figures/fig5_sensitivity.png) | Sensitivity analyses |

![Slope forest](figures/fig2_slope_forest.png)

Result tables are in [`results/`](results/), organised by phase (`phase0` … `phase4`), plus `results.json` and `verification.csv`.

## Limitations

- **PAT includes PEP**, so the association is not attributable to arterial transit alone. HR adjustment is only a partial proxy for PEP.
- **The earlobe sensor's fixed processing delay is uncorrected.** Median ear and finger PAT are almost equal (273 vs 274 ms). The delay cancels in within-person slopes, but absolute ear PAT and ΔPAT are not physiological.
- **The setting is narrow:** healthy volunteers, laboratory recordings and a 1 kHz research acquisition. The null quality-aware result may not hold for wearable data.
- **No clinical BP accuracy** is claimed against any standard, and no BP monitor was built.
- **Held-out generalisation was not established** for earlobe PAT.
- **Per-person calibration is required** (null between-person slope).
- **No earlobe-cuff mechanism is tested.** PAT is a timing measure; it is not the PPG response to applied pressure that a cuff relies on.
- **Earlier pipeline bug.** In the first extraction, a polarity heuristic inverted the ear signal in 12 records. It was found and fixed before any BP association was computed (decision D11).

## Reproduce

From the repository root:

```bash
make test      # includes this experiment's 10 tests
make verify    # independent recomputation of the six primary slopes and the Holm step
make exp3      # gates and Phases 2–4 from data_derived/ (~2.5 min)
```

Or from this folder:

```bash
python scripts/phase0_audit.py
python scripts/run_analysis.py --root data_derived --out results
python scripts/make_figures.py
```

Code lives in [`src/auricle_pat/`](src/auricle_pat/): `fetch.py`, `extract.py`, `windows.py`, `models.py` and `evaluate.py`.

**Provenance.** This experiment was developed in a separate working repository (final commit `afdda17`, 2026-12-08) and copied here with its protocol, decision log, derived data, results and figures. Its outputs reproduce exactly from this location.
