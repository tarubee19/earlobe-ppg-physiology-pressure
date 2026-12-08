# Project summaries (Experiments 1–3)

**Earlobe versus Finger PPG Responses to Cold-Pressor Vasoconstriction** | Python, WFDB, SciPy | Pre-registered

- Pre-registered a paired comparison of earlobe and finger PPG, recorded at the same time, during cold-pressor vasoconstriction. Data: Auricle, 39 participants, 67 episodes, 1 kHz with a continuous BP reference. Built a WFDB pipeline with beat-quality gating and independent verification.
- Found that the earlobe pulse is markedly more stable than the finger pulse. Finger amplitude fell 55 % while earlobe amplitude was preserved (+3 %). The ear–finger difference was 0.83 (95 % CI 0.70–0.97, p = 3.6 × 10⁻¹²), held in all 39 participants, and was robust across pre-registered sensitivity analyses.

**Person- vs Session-Level Variability of Contact-Pressure Effects on PPG Amplitude** | Python, REML meta-analysis | Pre-registered

- Implemented a three-level REML meta-analysis from scratch to separate person-level from session-level variability in contact-pressure effects on wrist PPG. Data: WF-PPG, 27 participants, 139 sessions, 40,891 beats.
- Found a consistent pressure-induced amplitude reduction of 25 % per 100 load units (95 % CI 19–30 %, p < 10⁻¹²), while an unpressed finger control was unchanged. 80 % of response variability arose between sessions versus ~1 % between participants, which points to session-level calibration as a design priority for cuff-based PPG.

**Earlobe Pulse Arrival Time for Within-Person Blood Pressure Tracking** | Python, statsmodels | Pre-registered

- Built a reproducible pipeline for ECG-to-PPG pulse arrival time (PAT) across 185k beats from 40 participants (Auricle, 1 kHz earlobe/finger PPG with continuous CNAP BP), including template-based beat quality control, 2 ms timing precision and within- vs between-person mixed models.
- Found that earlobe PAT tracks within-person blood pressure (−3.2 mmHg SBP per 10 ms, 95 % CI −4.1 to −2.3, Holm p = 3 × 10⁻¹¹). The slope was robust to leaving out any participant and persisted after heart-rate and phase adjustment. Leave-one-participant-out evaluation against HR and activity baselines showed that per-person calibration is required.

**Compact (one line each)**

- Auricle, 39 participants: during cold pressor, finger PPG amplitude fell 55 % while the earlobe was preserved. The ear–finger difference was 0.83 (95 % CI 0.70–0.97) and held in 39/39 participants.
- WF-PPG, 27 participants and 139 sessions, three-level REML: contact pressure reduced PPG amplitude by 25 % per 100 load units. 80 % of the variability was session-level vs ~1 % person-level.
- Auricle, 40 participants: a 10 ms shorter earlobe pulse arrival time went with 3.2 mmHg higher SBP within person (95 % CI 2.3–4.1, Holm p = 3 × 10⁻¹¹); per-person calibration required.
