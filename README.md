# Earlobe PPG Physiology and Contact-Pressure Response

These are two pre-registered studies on public datasets. Each one characterises a property that a **wearable earlobe-cuff blood-pressure monitor** relies on:

1. **How does the earlobe pulse respond to vasoconstriction, compared with the finger?** Dataset: Auricle.
2. **How consistently does applied contact pressure change the PPG pulse, across people and across sessions?** Dataset: WF-PPG.

Both protocols were frozen in git before any analysis. All inference is at the participant level, using:

- Wilcoxon signed-rank tests;
- Hodges–Lehmann estimates;
- participant-bootstrap 95 % confidence intervals;
- Holm correction.

Each primary result is independently recomputed by `scripts/verify_results.py`.

---

## Study 1: Earlobe vs finger PPG during cold-pressor vasoconstriction

**Data:** [Auricle v1.0.1](https://physionet.org/content/auricle/1.0.1/) (PhysioNet)

- 39 participants and 67 cold-pressor episodes;
- earlobe and finger PPG recorded simultaneously at 1 kHz;
- continuous CNAP blood pressure.

**Method**

- **Windows:** taken from the annotations. The baseline is the 60 s before onset; the stimulus window is 30–90 s after onset.
- **Beats:** foot-to-foot beat segmentation, keeping beats with template correlation ≥ 0.85.
- **Endpoint:** the participant-level paired endpoint is **D = Δln A(ear) − Δln A(finger)**.

![Study 1](figures/s1_ear_vs_finger.png)

**Result**

| | Value |
|---|---|
| Finger pulse amplitude | **−55 %** (falls in 38/39 participants) |
| Earlobe pulse amplitude | **+3 %** (95 % CI −7 to +15 %): preserved |
| Ear − finger difference D | **0.83** (95 % CI 0.70–0.97), p = 3.6 × 10⁻¹² |
| Participants with D > 0 | **39 / 39** |
| Sensitivity analyses (threshold, filter, amplitude metric, first session, rest-preceded) | D = 0.81–0.97 |
| Exercise (secondary, Holm) | D = 0.28, p_holm = 0.0001 |

During sympathetic vasoconstriction, the earlobe pulse stays much more stable than the finger pulse. This is consistent with earlier small-sample reports (Awad et al., 2001). The analysis is in `src/pfp/study1_analysis.py`, and the outputs are in `results/study1_auricle/`.

---

## Study 2: Person- vs session-level variability of the contact-pressure response

**Data:** [WF-PPG](https://doi.org/10.1038/s41597-025-04453-7) (Ho et al., 2025, *Sci Data*)

- 27 participants and 139 sessions;
- 40,891 wrist–finger beat pairs;
- clamp load measured by a load cell.

**Method**

1. For each session, regress beat-level ln amplitude on load and time, with moving-block bootstrap standard errors.
2. Pool the session slopes with a **three-level random-effects meta-analysis** (sessions nested in persons). It is fitted by closed-form REML, implemented from scratch (`src/pfp/hetero.py`) and unit-tested for parameter recovery.

![Study 2 forest](figures/s2_forest_log_amp.png)
![Study 2 variance](figures/s2_variance_decomposition.png)

**Result**

| | Value |
|---|---|
| Pooled amplitude change | **−25 % per 100 load units** (95 % CI −30 to −19 %), p < 10⁻¹² |
| Variance between sessions (I²) | **80 %** |
| Variance between participants (I²) | **~1 %** |
| Unpressed finger control | unchanged (μ −0.012, p = 0.34) |
| Secondary features (Holm) | ln PI −0.29, rise −13.9 ms, width −18.0 ms, area −0.015 (all p_holm < 0.005) |

Contact pressure reduces the local PPG amplitude consistently, and the unpressed finger is unaffected. The size of the response, however, is set mainly by the session rather than by the person. A cuff-based PPG method should therefore calibrate per session.

The analysis is in `src/pfp/study2_wf_pressure.py`, and the outputs are in `results/study2_wf_pressure/`.

---

## Repository layout

```
src/pfp/      auricle_extract.py (WFDB → window features), study1_analysis.py,
              study2_wf_pressure.py, hetero.py (3-level REML), stats.py, beat-feature modules
tests/        REML recovery/null tests, Study 1 window-construction tests
scripts/      verify_results.py (independent recomputation), make_figures.py
colab/        download_auricle.sh, run_extract_auricle.sh (raw extraction on Colab)
inputs/       WF-PPG derived beat table (feature level, no raw waveforms)
results/      study1_auricle/, study2_wf_pressure/, verification.csv
figures/      publication figures
docs/         frozen protocol, decision log, dataset audit, literature matrix
CV_SUMMARY.md project summaries
```

## Reproduce

```bash
pip install -r requirements.txt
# Study 1: raw extraction needs the Auricle WFDB files (~16 GB); run on Colab with colab/run_extract_auricle.sh,
# or from the included derived table:
PYTHONPATH=src python -m pfp.study1_analysis --windows results/study1_auricle/study1_windows.csv.gz --out results/study1_auricle
# Study 2: runs from the included derived beat table (~6 min)
PYTHONPATH=src python -m pfp.study2_wf_pressure --prr inputs/wf_ppg --out results/study2_wf_pressure
# Verification, tests, figures
python scripts/verify_results.py && PYTHONPATH=src pytest -q tests && python scripts/make_figures.py
```

## Notes

- **Scope:** physiological and sensing characterisation from public datasets.
- **Data and licences:** Auricle is ODC-By 1.0 and WF-PPG is ODC-By. Only derived feature tables are included; there are no raw waveforms.
- **Docs:** `docs/` holds the original frozen protocol for the wider three-dataset portfolio. These are its Study 1 (Auricle) and Study 3 (WF-PPG).
- **Licence:** MIT.
