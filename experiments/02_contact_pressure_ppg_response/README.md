# Experiment 2: Person- vs Session-Level Variability of the PPG Response to Contact Pressure

[← Experiment 1](../01_earlobe_vs_finger_cold_pressor/README.md) · [Portfolio overview](../../README.md) · [Experiment 3 →](../03_earlobe_pat_bp_tracking/README.md)

**Research question.** Contact pressure changes the PPG pulse. How consistent is that response, and does it vary more between people or between recording sessions of the same person?

**Answer.**
- Pressure reduced wrist PPG amplitude by 25 % per 100 load units, while the unpressed finger control was unchanged.
- About 80 % of the variability in this pressure response was between sessions, against about 1 % between participants.
- A cuff-based PPG method should therefore expect to calibrate per session rather than per person.

![Pooled pressure slope](figures/fig_forest_pressure_slope.png)

## Pre-registered hypotheses

- **H3.1 (primary):** the pooled within-session slope of ln amplitude on load is negative. **Supported** (p < 10⁻¹²). The protocol declares a "consistent direction" only if the upper 95 % prediction-interval bound is also below zero. **It is not** (+0.45), so a consistent direction for every new session is not claimed.
- **H3.2 (primary, descriptive):** the person-level and session-level shares of slope variance.
- **H3.3 (secondary, Holm over 4):** the same test for ln PI, rise time, width and area. All four were significant.
- **Exploratory relative BP:** runs only if the BP labels pass a feasibility gate. They did not; see below.

The protocol is in [`docs/protocols/protocol_exp01_exp02_v1.md`](../../docs/protocols/protocol_exp01_exp02_v1.md), where this study is numbered "Study 3".

## Data

- **Dataset:** [WF-PPG](https://doi.org/10.1038/s41597-025-04453-7) (Ho et al., 2025; ODC-By).
- **Recordings:** wrist PPG under a clamp with a load cell, plus a finger PPG channel that is not pressed.
- **Sample:** 27 participants and 139 sessions (of 165), 40,891 beats.
- **In this repo:** the derived beat table [`data_derived/`](data_derived/) (feature level, no raw waveforms).

## Methods

1. **Per-session slopes.** For each session, regress beat-level ln amplitude on load/100 and time. Standard errors come from a moving-block bootstrap (blocks of 20 beats, 1,000 replicates).
2. **Pooling.** The 139 slopes are combined in a three-level random-effects meta-analysis (sessions nested in persons). It uses closed-form REML implemented from scratch in [`src/earlobe_ppg/hetero.py`](../../src/earlobe_ppg/hetero.py) and is unit-tested for parameter recovery.
3. **Outputs:** the pooled effect, τ_person and τ_session with cluster-bootstrap CIs, I² shares, 95 % prediction intervals and participant BLUPs.

## Results

| Quantity | Value |
|---|---|
| **Pooled slope μ** | **−0.286 ± 0.038 ln units per 100 load units**, about −25 % (95 % CI −30 to −19 %) |
| τ_person / τ_session | 0.036 (0–0.186) / 0.336 (0.246–0.413) |
| I² person / session | 0.9 % / 79.9 % |
| Direction | 25/27 raw participant means negative; 27/27 BLUPs negative; 101/139 sessions negative |
| 95 % prediction interval, new session | −1.02 to +0.45 (about −64 % to +57 %) |
| Unpressed finger control | μ = −0.012, p = 0.34 |
| Secondary features (Holm) | ln PI −0.29; rise time −13.9 ms; width −18.0 ms; area −0.015; all p_holm < 0.005 |
| Sensitivity (block length, time model, class filter, load IQR, two-level) | μ = −0.195 to −0.315 |
| BP feasibility gate | **Failed.** One cuff BP label per session; within-person SBP SD 3.98 mmHg < 8 mmHg. No BP model was trained. |

![Variance decomposition](figures/fig_variance_decomposition.png)

Result files are in [`results/`](results/): `heterogeneity_main.csv`, `heterogeneity_sensitivity.csv`, `session_slopes.csv` and `bp_gate.json`.

## Interpretation

The direction of the pressure effect is expected. The new part is the decomposition: almost all of the variability in the pressure response sits at the session level, which includes re-placement, contact and physiological state. For a cuff-based method this argues for per-session calibration of the pressure–PPG relationship.

## Limitations

- These are **wrist** data with an uncalibrated load cell, not earlobe data under a calibrated cuff. The experiment does not test an earlobe-cuff mechanism.
- **No BP prediction.** The BP labels failed the pre-registered gate.
- The ~1 % person-level share is imprecise (τ_person CI 0–0.19).
- The prediction interval for a new session spans zero.

## Reproduce

From the repository root:

```bash
make exp2      # session slopes and the three-level meta-analysis (~6 min)
make verify    # independent DerSimonian–Laird recomputation of μ
```

Code is in [`src/earlobe_ppg/study2_wf_pressure.py`](../../src/earlobe_ppg/study2_wf_pressure.py) and `hetero.py`.
