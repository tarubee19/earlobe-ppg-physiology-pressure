# CV entries

**Earlobe versus Finger PPG Responses to Cold-Pressor Vasoconstriction** | Python, WFDB, SciPy | Pre-registered

- Pre-registered a paired comparison of earlobe and finger PPG, recorded at the same time, during cold-pressor vasoconstriction. Data: Auricle, 39 participants, 67 episodes, 1 kHz with a continuous BP reference. Built a WFDB pipeline with beat-quality gating and independent verification.
- Found that the earlobe pulse is markedly more stable than the finger pulse. Finger amplitude fell 55 % while earlobe amplitude was preserved (+3 %). The ear–finger difference was 0.83 (95 % CI 0.70–0.97, p = 3.6 × 10⁻¹²), held in all 39 participants, and was robust across pre-registered sensitivity analyses.

**Person- vs Session-Level Variability of Contact-Pressure Effects on PPG Amplitude** | Python, REML meta-analysis | Pre-registered

- Implemented a three-level REML meta-analysis from scratch to separate person-level from session-level variability in contact-pressure effects on wrist PPG. Data: WF-PPG, 27 participants, 139 sessions, 40,891 beats.
- Found a consistent pressure-induced amplitude reduction of 25 % per 100 load units (95 % CI 19–30 %, p < 10⁻¹²), while an unpressed finger control was unchanged. 80 % of response variability arose between sessions versus ~1 % between participants, which points to session-level calibration as a design priority for cuff-based PPG.

**Compact (one line each)**

- Auricle, 39 participants: during cold pressor, finger PPG amplitude fell 55 % while the earlobe was preserved. The ear–finger difference was 0.83 (95 % CI 0.70–0.97) and held in 39/39 participants.
- WF-PPG, 27 participants and 139 sessions, three-level REML: contact pressure reduced PPG amplitude by 25 % per 100 load units. 80 % of the variability was session-level vs ~1 % person-level.
