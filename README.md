# Earlobe PPG for Blood-Pressure Sensing: Physiology, Pressure Response and Pulse Timing

**Three pre-registered analyses of public physiological datasets, motivated by continuous blood-pressure monitoring with a wearable earlobe cuff**

An earlobe-cuff BP monitor relies on three things:

- the earlobe pulse must be a usable signal that is not dominated by vasomotor tone;
- its PPG response to applied pressure must be predictable;
- something measurable at the earlobe must follow blood-pressure changes.

I tested each of these on public data, using pre-registered protocols, participant-level statistics and independent verification of every headline number. The experiments motivate earlobe-cuff work; they do not build or validate a BP device.

![Research overview: three experiments and the earlobe-cuff direction they inform](docs/figures/research_overview.png)

## Results at a glance

| | Experiment | Data | Key verified result | Role |
|---|---|---|---|---|
| 1 | [Earlobe vs finger PPG during cold-pressor vasoconstriction](experiments/01_earlobe_vs_finger_cold_pressor/README.md) | Auricle · 39 participants | Finger amplitude **−55 %**, earlobe **+3 %** (CI −7 to +15 %). Ear − finger D = **0.83** (0.70–0.97), p = 3.6 × 10⁻¹², positive in **39/39** participants. | Strongest physiological result |
| 2 | [PPG response to contact pressure](experiments/02_contact_pressure_ppg_response/README.md) | WF-PPG · 27 participants, 139 sessions | Amplitude **−25 % per 100 load units** (−30 to −19 %). **~80 %** of the variability in that response is between sessions, **~1 %** between people. | Pressure-mechanism result |
| 3 | [Earlobe pulse arrival time and blood pressure](experiments/03_earlobe_pat_bp_tracking/README.md) | Auricle · 40 participants, ECG + CNAP | A 10 ms shorter earlobe PAT goes with **3.2 mmHg higher SBP** (2.3–4.1), Holm p = 3 × 10⁻¹¹; **2.2** (0.9–3.7) after heart-rate and phase adjustment. | Most BP-relevant result |

In Experiment 1, D is the ear-minus-finger difference of log amplitude ratios, not a standardised effect size.

## Lead result: earlobe pulse timing tracks blood pressure within each person

![Within-person earlobe and finger PAT vs SBP](experiments/03_earlobe_pat_bp_tracking/figures/fig1_within_person_pat_sbp.png)

*Each point is one 30-s window (2,516 earlobe windows from 40 participants). PAT and SBP are both centred on each participant's own mean, so the plot shows within-person variation only. The line is the mixed-model within-person slope. All inference is at the participant level.*

Across rest, cold-pressor, breath-hold, Valsalva and post-exercise recordings, shorter earlobe pulse arrival time (PAT) went with higher systolic BP in 33 of 40 participants. The slope held:

- when any single participant was left out (−2.9 to −3.5 mmHg per 10 ms);
- within resting windows alone;
- across all pre-registered sensitivity analyses.

**What it does not show.**

- **No cross-person calibration.** The between-person slope was null, so absolute PAT does not map to absolute BP without a per-person reference.
- **No held-out improvement.** For held-out participants, earlobe PAT did not significantly improve ΔSBP prediction beyond heart rate and activity phase (RMSE 15.6 vs 16.5 mmHg).
- **Not pure transit time.** PAT includes the pre-ejection period, as the schematic below shows.

![Schematic of what PAT measures: pre-ejection period plus pulse transit time](docs/figures/pat_schematic.png)

## How the experiments connect to earlobe-cuff BP monitoring

1. **The earlobe is a different vascular bed from the finger** (Exp. 1). Its pulse amplitude barely changed during a sympathetic challenge that halved finger amplitude. An earlobe sensor should be less confounded by vasomotor tone.
2. **Applied pressure systematically reshapes the PPG pulse, but by an amount that varies mainly from session to session** (Exp. 2, wrist data). A pressure-based method will need per-session calibration of the pressure–PPG relationship.
3. **An earlobe pulse feature carries within-person BP-trend information** (Exp. 3). Its calibration and generalisation requirements remain open.
4. **No experiment combines earlobe PPG, controlled cuff pressure and a BP reference.** That combination is what an earlobe-cuff study measures. These results suggest what such a study must control for: vasomotor state, session-level contact variability and per-person calibration.

## Methods and skills

| Skill | Where it is demonstrated |
|---|---|
| Physiological signal processing (1 kHz ECG and PPG, WFDB) | R-peak detection, zero-phase filtering, polarity checks, foot-to-foot and upslope beat segmentation (Exp. 1, 3) |
| Beat-level feature extraction | Amplitude, rise time, width and area (Exp. 1, 2); perfusion index (Exp. 2); pulse arrival time at two sites (Exp. 3) |
| Signal-quality assessment | Template-correlation gating; amplitude, RR and ECG consistency checks; split-half timing precision; quality-aware vs conventional estimators (Exp. 1, 3) |
| Pressure-dependent waveform analysis | Per-session load slopes with moving-block bootstrap; three-level REML meta-analysis implemented from scratch (Exp. 2) |
| Within-person and mixed-effects statistics | Within/between decomposition, random-slope mixed models, participant bootstrap, Holm correction (Exp. 1, 3) |
| Generalisation testing without leakage | Leave-one-participant-out evaluation against HR-only, phase-only and zero-change baselines (Exp. 3) |
| Hypothesis-driven, reproducible research | Protocols frozen in git before analysis, dated decision logs, feasibility gates that can stop BP modelling (one did, in Exp. 2), independent recomputation scripts, unit tests on synthetic signals |

Not demonstrated here: hardware design, human-subject data collection, and machine-learning BP estimators beyond linear held-out models.

## Limitations

| Experiment | What it does **not** establish |
|---|---|
| 1 | Any BP monitoring or estimation: it is a physiological comparison. A rest-period control showed a smaller ear–finger difference (D = 0.24), and individual earlobe responses varied (−40 % to +149 %). |
| 2 | An earlobe-cuff mechanism or BP prediction. The data are wrist PPG with an uncalibrated load cell. The BP labels failed the pre-registered feasibility gate, so no BP model was trained. The prediction interval for a new session spans zero. |
| 3 | Clinical BP accuracy, held-out generalisation of earlobe PAT, or cross-person calibration. PAT includes the pre-ejection period and an uncorrected sensor delay; participants were healthy and in a laboratory. |

Negative and null results are reported in full in each experiment's README: the Exp. 2 BP gate, and hypotheses H3 and H5 of Exp. 3.

## Repository structure

```
README.md                                   portfolio overview (this page)
experiments/
  01_earlobe_vs_finger_cold_pressor/        README · results/ · figures/ · colab/ (raw extraction)
  02_contact_pressure_ppg_response/         README · data_derived/ · results/ · figures/
  03_earlobe_pat_bp_tracking/               README · report/ (PDF) · protocol/ · src/ · scripts/ · tests/
                                            data_derived/ · results/ · figures/ · colab/
src/earlobe_ppg/                            code shared by Experiments 1 and 2
scripts/                                    verify_results.py · make_figures.py · make_overview_figures.py
tests/                                      unit tests for Experiments 1 and 2
docs/
  protocols/                                frozen protocol, decision log and dataset audit (Exp. 1, 2)
  figures/                                  overview diagram and PAT schematic
  references/literature_matrix.csv          verified background sources
  verification_exp01_exp02.csv              independent recomputation output (Exp. 1, 2)
```

## Reproduce

```bash
pip install -r requirements.txt
make test        # 15 unit tests across the three experiments
make verify      # independent recomputation of the headline numbers
make exp1        # ~2 min    (each experiment reruns from derived tables in this repo)
make exp2        # ~6 min
make exp3        # ~2.5 min
make figures
```

Raw waveforms are not redistributed. Experiments 1 and 3 can be re-extracted from PhysioNet with the scripts in their `colab/` folders. For Experiment 2 the derived beat table is included and reproduces every reported number; its raw-signal extraction step is not part of this repository.

## Data, licences and citation

- **Auricle v1.0.1**: Christofferson et al., PhysioNet 2026, [doi:10.13026/pmet-th75](https://doi.org/10.13026/pmet-th75), ODC-By 1.0. Used in Experiments 1 and 3.
- **WF-PPG**: Ho et al., *Scientific Data* 12, 2025, [doi:10.1038/s41597-025-04453-7](https://doi.org/10.1038/s41597-025-04453-7), ODC-By. Used in Experiment 2.
- Only derived feature tables are included. The code is MIT-licensed.
- Please cite this repository via [`CITATION.cff`](CITATION.cff), and cite the datasets.
