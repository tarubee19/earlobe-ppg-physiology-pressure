# Phase 0 audit: three-dataset PPG portfolio

*2026-12-08. Machine-readable version: `docs/manifest.json`.*

## 1. Prior work located

| Project (local path) | Dataset | What it already did | Consequence for this portfolio |
|---|---|---|---|
| `wearable-ppg-signal-quality-hr` | Multi-site PPG | HR, SQI, rejection, participant-disjoint evaluation | Not used (out of scope) |
| `pressure-aware-ppg` | WF-PPG, PTT-PPG | Pressure-associated morphology; timing correction (no gain); PTT static load-level replication | Loader `pa_ppg/ptt.py` and site pairing D13 reused for Study 2 |
| `pressure_response_reliability_ppg` | WF-PPG, PTT-PPG | A1 associations and curves (nonlinearity not supported); A2 repeatability (slope ICC −0.07 to 0.29); B1 reliability model (negative); B2 BP gate **closed** (within-person SD 4.77 mmHg); Phase 6 PTT replication | WF beat table reused; **Study 3 must not repeat A1/A2/B2** |
| `earcuff_project` Exp 1 | WF-PPG | Within- vs between-session decomposition, order/time adjustment, **finger negative control**, high-pressure concentration (not supported) | **Study 3 must not repeat the order/finger decomposition** |
| `earcuff_project` Exp 2 | Auricle | Ear-only morphology → ΔSBP/ΔDBP prediction (not supported); ear features in windows incl. cold pressor | Ear/Activity/CNAP readers and beat features reused. **Finger PPG never analysed**, so Study 1 is new |
| `earlobe-sweep-sim` | Simulation | Simulation only | Cited as simulation, never as validation |

## 2. Dataset verification

The full verification is in `manifest.json`. Key points:

- **Auricle:**
  - Sites verified from PhysioNet: ear PPG on the left earlobe (Nonin transmissive), finger PPG on the left index finger, CNAP on the right hand. Recorded at 1 kHz.
  - The cold pressor is 180 s in all 70 episodes, from 41 participants (non-clinical only). 49 episodes are preceded by rest and 21 by an unlabelled interval.
  - The ear output is AC-coupled, so ear perfusion index cannot be computed. The **primary endpoint uses AC amplitude only**. Finger DC is audited during extraction and reported.
- **PTT-PPG:** 66 records (22 × sit/walk/run), 500 Hz, 18 channels (ECG, 6 PPG, 2 load cells, 3 temperatures, 3-axis accelerometer and gyroscope). Load is in NU, uncalibrated. BP is recorded at record start and end only.
- **WF-PPG:** reused beat table, 40,891 beats, 27 participants, 165 sessions. Session order and pressure are only weakly correlated within participants (median Spearman 0.14), so the two can be separated.

## 3. Endpoint feasibility

| Study | Primary endpoint | Measurable? | Blocker / risk |
|---|---|---|---|
| 1 Auricle | Participant-level D = Δlog A_ear − Δlog A_finger, cold pressor | Yes, if finger PPG is pulsatile in most records (checked at extraction) | Finger polarity/quality unknown until extraction; ≤ 41 participants |
| 2 PTT-PPG | Participant-level cross-validated ΔR² of beat template-correlation from load features beyond IMU | Yes | ECG R-peak detection during running; uncalibrated load |
| 3 WF-PPG | Heterogeneity decomposition (person vs session vs sampling) of within-session pressure slopes; prediction interval | Yes, from the existing beat table | Only sessions with enough within-session pressure range contribute |
| 3 WF-PPG BP (exploratory) | ΔBP vs pressure-response features | **Pre-registered expectation: unsupported** (one cuff reading per session, taken before the pressure change; within-person SD 4.77 mmHg; 6 participants with duplicated labels) | Re-verified from the saved tables; no model is trained if the gate fails |

## 4. Leakage and overlap risks

- **Study 2 template leakage:** a template built from sitting beats and then evaluated on the same beats. Rule: the template is built from the first half of the sitting record, and sitting beats are evaluated only from the second half.
- **Study 2 within-person CV:** time-blocked folds, not random beats.
- **Study 3 overlap:** the means and signs of pressure associations, the order/finger decomposition and the high-pressure test are prior results. They are cited, not re-reported as new.
- **Study 1:** windows are defined from activity annotations only, before any amplitude is seen. Quality thresholds are fixed in the protocol.

## 5. Environment

- Local sandbox: statistics, Study 3, tests and reporting.
- Colab (runner on Drive): Auricle and PTT-PPG raw extraction, checkpointed per record, as in earlier projects.
- No raw data enters the repository.
