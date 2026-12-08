# Experiment 1: Earlobe vs Finger PPG During Cold-Pressor Vasoconstriction

[← Portfolio overview](../../README.md) · [Experiment 2 →](../02_contact_pressure_ppg_response/README.md)

**Research question.** Is the earlobe PPG pulse less affected by sympathetic vasoconstriction than the finger pulse that dominates most PPG work?

**Answer.** Yes, on average. During the cold pressor test, finger pulse amplitude fell by 55 % while earlobe amplitude was preserved (+3 %). The paired ear–finger difference was positive in all 39 participants.

![Earlobe vs finger](figures/fig_ear_vs_finger_cold_pressor.png)

## Pre-registered hypotheses

- **H1.1 (primary):** D ≠ 0 during the cold pressor, with D > 0 expected (the ear amplitude falls less). **Supported.**
- **H1.2 (secondary, Holm over 3):** D ≠ 0 for breath hold, Valsalva and exercise. **Supported for exercise only:** D = 0.28, p_holm = 0.0001. Breath hold (p_holm = 0.07) and Valsalva (p_holm = 0.54) were not significant.
- **H1.3 (secondary, Holm over 4):** ear − finger differences in the cold-pressor change of rise time, width, area and systolic-peak position. **Not supported:** no feature survived Holm correction (smallest p_holm = 0.06).

The protocol was frozen in git before analysis: [`docs/protocols/protocol_exp01_exp02_v1.md`](../../docs/protocols/protocol_exp01_exp02_v1.md).

## Data

- **Dataset:** [Auricle v1.0.1](https://physionet.org/content/auricle/1.0.1/) (PhysioNet, ODC-By 1.0).
- **Recordings:** earlobe PPG (transmissive ear clip) and finger PPG recorded together at 1 kHz, with continuous CNAP BP.
- **Sample:** 39 non-clinical participants, 67 cold-pressor episodes.
- **In this repo:** derived window tables only. Raw waveforms are downloaded from PhysioNet by `colab/`.

## Methods

- **Windows** are set from the annotations alone, before any amplitude is seen:
  - baseline is the 60 s ending 10 s before cold-pressor onset, restricted to rest or unlabelled samples;
  - the stimulus window is 30–90 s after onset.
- **Beats:** foot-to-foot segmentation. A beat is kept if it correlates ≥ 0.85 with the window template; a window needs ≥ 10 valid beats.
- **Endpoint:** D = Δln A(ear) − Δln A(finger), averaged per session, then per participant. D is a difference of log amplitude ratios, not a standardised effect size.
- **Statistics:** Wilcoxon signed-rank test, Hodges–Lehmann estimate, participant bootstrap CI, and Holm correction for secondary families.

## Results

| Quantity | Value |
|---|---|
| Finger Δln A | −0.800 (95 % CI −0.938 to −0.659), about −55 %; fell in 38/39 participants |
| Earlobe Δln A | +0.030 (−0.070 to +0.138), about +3 %; p = 0.62 |
| **D (primary)** | **0.829 (0.701–0.967)**; Hodges–Lehmann 0.807; p = 3.6 × 10⁻¹²; positive in 39/39 |
| Sensitivity: 90-s window, no template filter, p95–p5 amplitude, first session, rest-preceded | D = 0.81–0.97, positive in every participant |
| Sensitivity: longer 60–180 s window | D = 0.52, positive in 37/39 |
| Secondary manoeuvres (Holm over 3) | Exercise D = 0.28 (0.13–0.43), p_holm = 0.0001; breath hold D = 0.08, p_holm = 0.07; Valsalva D = −0.01, p_holm = 0.54 |
| Secondary morphology (Holm over 4) | No ear − finger difference significant (p_holm 0.06–1.00) |
| Rest-period control (no stimulus) | D = 0.24 (0.02–0.58), n = 31; cold pressor minus rest 0.52 (0.21–0.76) |

Result files are in [`results/`](results/): `results.json`, `sensitivity_primary.csv`, `participant_D_cpt.csv`, `secondary_S1_maneuvers.csv` and `secondary_S2_morphology.csv`.

## Interpretation

On average, the earlobe pulse is much less sensitive to sympathetic vasoconstriction than the finger pulse. For an earlobe sensor this means that pulse-amplitude changes at the ear are less dominated by vasomotor tone, which is a confound for any PPG-based BP method.

## Limitations

- This is a physiological comparison. It involves no BP monitoring and no BP estimation.
- The design is observational. The ear sensor's AC-coupled output has no DC component, so no perfusion index can be computed.
- A rest-period control showed a smaller, non-zero ear–finger difference (D = 0.24). Part of D reflects resting variability, although the cold-pressor effect exceeds it.
- The stable earlobe is an average. Individual earlobe changes ranged from −40 % to +149 %.
- The direction agrees with earlier small studies (Awad et al., 2001). The contribution here is a pre-registered, participant-level quantification.

## Reproduce

From the repository root:

```bash
make exp1      # statistics from the derived window table (~2 min)
make verify    # independent recomputation of D and its p-value
```

The raw extraction from PhysioNet runs on Colab with `colab/run_extract_auricle.sh`. Code is in [`src/earlobe_ppg/`](../../src/earlobe_ppg/) (`auricle_extract.py`, `study1_analysis.py`, `stats.py`).
