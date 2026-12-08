# Earlobe PPG Physiology and Contact-Pressure Response

**Two pre-registered analyses of public datasets, motivated by wearable earlobe-cuff blood-pressure sensing.**

## Research questions

An earlobe cuff would infer blood pressure from how the earlobe pulse changes with applied pressure. That needs two things to hold:

1. **Site physiology.** Is the earlobe pulse less affected by sympathetic vasoconstriction than the finger pulse, which dominates most PPG work? *(Study 1)*
2. **Pressure-response reproducibility.** How consistently does contact pressure change the PPG pulse, across people and across recording sessions? *(Study 2)*

## Datasets (public, open licences)

| | Dataset | Data analysed |
|---|---|---|
| Study 1 | [Auricle v1.0.1](https://physionet.org/content/auricle/1.0.1/) (PhysioNet) | 39 participants, 67 cold-pressor episodes. Earlobe and finger PPG recorded simultaneously at 1 kHz, with continuous BP. |
| Study 2 | [WF-PPG](https://doi.org/10.1038/s41597-025-04453-7) (Ho et al., 2025) | 27 participants, 139 sessions, 40,891 wrist beats with clamp load, plus a finger control channel. |

## Headline findings

1. **The earlobe pulse stays stable while the finger's collapses.** In the cold pressor test, finger pulse amplitude fell **55 %** (38 of 39 participants). Earlobe amplitude was preserved (**+3 %**, 95 % CI −7 to +15 %). The paired ear–finger difference was **D = 0.83** (95 % CI 0.70–0.97, p = 3.6 × 10⁻¹²), positive in **39/39** participants.
2. **Contact pressure reduces PPG amplitude, and the response varies mainly by session.** A three-level REML meta-analysis gave **−25 % per 100 load units** (95 % CI −30 to −19 %), with the unpressed finger control unchanged. About **80 %** of the variability in the response was between sessions, versus **~1 %** between participants.
3. **Design implication.** A cuff-based PPG method should expect to calibrate per session rather than per person.

![Study 1](figures/s1_ear_vs_finger.png)

## Limitations

- **No earlobe cuff, no BP estimation.** Study 1 is earlobe vs finger physiology. Study 2 is wrist data with load in uncalibrated load-cell units. Neither is a BP-estimation or device-validation result. A pre-registered gate found too little within-person BP variation in WF-PPG (one label per session, SD 3.98 mmHg), so no BP model was trained.
- **Study 1** is an observational paired design with AC-coupled outputs, so no perfusion index. A rest-period control showed a smaller, non-zero difference (D = 0.24), so the cold-pressor effect is measured against some resting variability. The stable-earlobe finding is about the mean: individual earlobe changes ranged from −40 % to +149 %. The direction agrees with earlier small studies (Awad et al., 2001); the contribution is the participant-level quantification.
- **Study 2.** The direction of the pressure effect is expected. The new part is the person- vs session-level split. The ~1 % person-level share is imprecise (τ_person CI 0–0.19), and the 95 % prediction interval for a new session spans zero (−64 % to +57 %).
- Healthy samples of 27–39; no clinical or causal claims.

## Reproduce

```bash
pip install -r requirements.txt
make test verify          # 5 unit tests + independent recomputation of the primary results
make study1               # ~2 min, from the derived window table
make study2               # ~6 min, from the included derived WF-PPG beat table
make figures
```

Raw Auricle extraction (~16 GB) is in `colab/` and is not needed to reproduce the numbers above. No raw waveforms are in this repository.

---

# Technical details

## Study 1: methods

- **Windows** come from the annotations alone. The baseline is the 60 s ending 10 s before cold-pressor onset, restricted to rest or unlabelled samples. The stimulus window is 30–90 s after onset.
- **Beats:** foot-to-foot segmentation. Beats were kept if their correlation with the window template was ≥ 0.85, and a window needed ≥ 10 valid beats.
- **Endpoint:** D = Δln A(ear) − Δln A(finger), averaged per session, then per participant.
- **Statistics:** Wilcoxon signed-rank, Hodges–Lehmann, participant bootstrap CI, Holm correction for secondary families.

| Result | Value |
|---|---|
| Finger Δln A | −0.800 (−0.938 to −0.659) → −55 % |
| Earlobe Δln A | +0.030 (−0.070 to +0.138), p = 0.62 → +3 % |
| D | 0.829 (0.701–0.967), Hodges–Lehmann 0.807 |
| Exercise (secondary, Holm) | D = 0.28, p_holm = 0.0001 |
| Sensitivity (90 s window, no template filter, p95–p5 amplitude, first session, rest-preceded) | D = 0.81–0.97, positive in every participant |
| Sensitivity (longer 60–180 s window) | D = 0.52, positive in 37/39 |
| Rest-period control | D = 0.24 (0.02–0.58); cold pressor minus rest 0.52 (0.21–0.76) |

Code: `src/earlobe_ppg/auricle_extract.py`, `study1_analysis.py`. Outputs: `results/study1_auricle/`.

## Study 2: methods

1. For each session, regress beat-level ln amplitude on load and time. Standard errors come from a moving-block bootstrap (blocks of 20 beats, 1,000 replicates).
2. Pool the 139 session slopes with a **three-level random-effects meta-analysis** (sessions nested in persons), fitted by closed-form REML (`hetero.py`), implemented from scratch and unit-tested for parameter recovery.
3. Report the pooled effect, τ_person, τ_session, I² shares, 95 % prediction intervals and participant BLUPs.

![Study 2 forest](figures/s2_forest_log_amp.png)
![Study 2 variance](figures/s2_variance_decomposition.png)

| Result | Value |
|---|---|
| Pooled slope μ | −0.286 ± 0.038 per 100 load units |
| τ_person / τ_session | 0.036 (0–0.186) / 0.336 (0.246–0.413) |
| I² person / session | 0.9 % / 79.9 % |
| Participants with negative mean | 25/27 raw, 27/27 shrunken (BLUP); 101/139 sessions negative |
| Finger control | μ = −0.012, p = 0.34 |
| Secondary features (Holm) | ln PI −0.29; rise −13.9 ms; width −18.0 ms; area −0.015; all p_holm < 0.005 |
| Sensitivity (block length, time model, class filter, load IQR, two-level) | μ = −0.195 to −0.315 |

Code: `src/earlobe_ppg/study2_wf_pressure.py`, `hetero.py`. Outputs: `results/study2_wf_pressure/`.

## Repository layout

```
src/earlobe_ppg/   auricle_extract.py       raw WFDB -> window features (Colab)
                   study1_analysis.py       Study 1 statistics
                   study2_wf_pressure.py    Study 2 session slopes + meta-analysis
                   hetero.py, stats.py      3-level REML; Wilcoxon / HL / bootstrap / Holm
tests/             REML recovery and null tests; Study 1 window construction
scripts/           verify_results.py (independent recomputation), make_figures.py
colab/             raw Auricle download and extraction
inputs/wf_ppg/     derived WF-PPG beat table (feature level)
results/           per-study outputs, verification.csv
figures/           figures used above
docs/              frozen protocol, decision log, dataset audit, literature matrix (see docs/README.md)
CV_SUMMARY.md      short project summaries
```

## Integrity

- The protocol (`docs/protocol_v1.md`) was frozen in git before any analysis, and every later decision is in `docs/decision_log.md`.
- `scripts/verify_results.py` recomputes each primary endpoint with separate code. All gating checks pass (`results/verification.csv`).

## Data and licence

Auricle and WF-PPG are both ODC-By. Only derived feature tables are included. Code is MIT (see `LICENSE`); please cite via `CITATION.cff`.
