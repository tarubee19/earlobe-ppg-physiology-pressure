# Frozen protocol v1.0: three-dataset PPG portfolio

**Status:** FROZEN 2026-12-08. Committed after the Phase 0 audit and before any new feature extraction or analysis. Deviations go to `docs/decision_log.md`. The participant is the unit of inference throughout.

## General rules

**Unit and resampling.** Beats and windows are never treated as independent. Every confirmatory test uses one value per participant. Bootstrap CIs use 10,000 participant resamples (seed 0) for primary endpoints and 2,000 for secondary ones.

**Effect sizes.** Every p-value is reported with:
- a Hodges–Lehmann or mean estimate;
- the matched-pairs rank-biserial r;
- n.

**Multiplicity.** Holm correction within each named family. Primary endpoints are single tests at α = 0.05, two-sided.

**Confirmatory vs exploratory.** Only the endpoints labelled *primary* or *secondary family* are confirmatory. Everything else is exploratory and labelled as such.

**Negative results.** These are reported as obtained. Hypotheses and windows are never changed after outcomes are seen.

---

## Study 1: Auricle, earlobe vs finger PPG responses to vasomotor challenges

**Question.** Does earlobe PPG amplitude respond differently from finger PPG amplitude during physiological challenges, especially the cold pressor?

**Hypotheses:**
- **H1.1 (primary):** D_CPT ≠ 0. Directional expectation from the literature: D > 0, i.e. the ear amplitude falls less.
- **H1.2 (secondary family S1, Holm over 3):** D ≠ 0 for breath hold, Valsalva and exercise.
- **H1.3 (secondary family S2, Holm over 4):** the ear − finger difference in cold-pressor change of rise time, width at 50 %, normalised area and systolic-peak position is ≠ 0.
- **Exploratory:**
  - association of Δlog A with ΔMAP (CNAP) per site;
  - heart-failure cohort;
  - cold-pressor time course.

**Cohort.**
- Primary: non-clinical records with a cold-pressor episode.
- Excluded: participants 5 and 23 (no pulsatile ear PPG).
- The heart-failure cohort is exploratory only (no cold pressor).

**Signal processing:** reuses the `earcuff_project` Exp 2 pipeline. Applied to each site, ear and finger:
1. Band-pass 0.5–8 Hz (3rd-order Butterworth, zero-phase) at 1 kHz, then take every 10th sample (100 Hz).
2. Polarity per record and site: positive skew of the derivative.
3. Beat feet: `find_peaks(-x, distance = 0.33 s, prominence = 0.25 × window p5–p95 range)`.
4. Beat features from `earppg.features.beat_features`.
5. **Valid beat:** foot-to-foot interval 330–1500 ms, amplitude > 0, and template correlation ≥ 0.85 with the window's median unit-normalised template.
6. **Valid window:** ≥ 10 valid beats.

**Windows.** Defined from `Activity_Annotations` only.
- Onset = the start of the activity segment.
- **Baseline B** = [onset − 70 s, onset − 10 s]. It must lie entirely inside segments coded rest (0) or not-applicable (9). If not, B shrinks to the longest such stretch ending at onset − 10 s, and must be ≥ 30 s; otherwise the episode is excluded.
- **Stimulus S:**
  - Cold pressor (primary): [onset + 30, onset + 90] s.
  - Breath hold and Valsalva: the whole 30-s episode.
  - Exercise: the whole episode.
  - Exploratory cold-pressor windows: [0, 30] and [90, 180] s.

**Endpoint.**
- A_site = median AC amplitude of valid beats in a window.
- Δlog A_site = ln A(S) − ln A(B).
- D = Δlog A_ear − Δlog A_finger.
- Averaged per participant: across episodes within a session, then across sessions.
- An episode needs valid B and S at **both** sites.

**Inference.**
- *Primary:* Wilcoxon signed-rank on participant D; Hodges–Lehmann estimate; bootstrap 95 % CI of mean D; rank-biserial r.
- Δlog A_ear and Δlog A_finger are reported separately with CIs (descriptive).
- *Secondary morphology:* D_f = Δf_ear − Δf_finger, where Δf = median feature(S) − median feature(B).

**Negative control (sham).**
- Rest segments ≥ 200 s.
- Pseudo-onset = segment start + 100 s.
- B = [t − 70, t − 10] s and S = [t + 30, t + 90] s, both inside the rest segment.
- D_sham is expected to be ≈ 0. Reported: the Wilcoxon test of D_sham, and the paired D_CPT − D_sham per participant.

**Exploratory BP coupling.**
- *Window MAP:* the median of calibrated CNAP Mean_BP beat values. Valid if coverage ≥ 80 %, ≥ 15 updates and MAP in 40–200 mmHg.
- *Across participants:* Spearman correlation of ΔMAP_CPT with Δlog A per site.
- *Within person:* repeated-measures correlation (all maneuvers) of ΔMAP with Δlog A per site. The ear − finger difference in r is tested by participant bootstrap.

**Sensitivity analyses:**
- template threshold 0.90, and no template filter;
- first session only;
- rest-preceded episodes only;
- stimulus [60, 180] s;
- window amplitude = p95 − p5 of the band-passed window instead of the beat median.

**Missing data.** Episodes lacking a valid window at either site are excluded and counted, by reason. No imputation.

**Interpretation limit.** A site difference does not establish that the ear is universally less vasomotor-sensitive, nor that a smaller amplitude change implies a smaller BP change. Sensor clip pressure, geometry and tissue may contribute.

---

## Study 2: PTT-PPG, contact-load fluctuation and beat-level PPG distortion

**Question.** Are dynamic sensor contact-load fluctuations associated with beat-level PPG waveform distortion beyond IMU-derived motion?

**Hypotheses:**
- **H2.1 (primary):** for the distal green site, load features improve the within-participant, cross-validated prediction of beat template correlation beyond IMU + HR + activity. Participant-level mean ΔR²_cv > 0.
- **H2.2 (secondary family, Holm over 3):**
  - the same at the proximal site;
  - the same for the log-amplitude deviation outcome (distal);
  - a site-specificity control: the distal outcome with the *own-site* load adds more than with the *other-site* load. Paired ΔR²_cv(own) − ΔR²_cv(other) > 0.
- **Exploratory:**
  - per-activity ΔR²;
  - lags (load window shifted by ±1 beat);
  - mixed-model coefficients;
  - sign consistency of the load-range coefficient.

**Data.**
- 66 records.
- Sites: distal = pleth_3 + lc_1; proximal = pleth_6 + lc_2 (prior decision D13).
- IMU = a_x, a_y, a_z, g_x, g_y, g_z. ECG for beat gating.

**Beats.**
- ECG band-passed 5–30 Hz. R-peaks by `find_peaks` (distance 0.3 s, height ≥ 0.35 × the 99th percentile of the rectified 10-s local signal). Both ECG polarities are tried; the one with more physiologic RR intervals is kept.
- Beat = [R_i, R_{i+1}). Valid if RR is 0.33–1.5 s.
- PPG: band-passed 0.5–8 Hz at 500 Hz. Polarity per record and site by the rise/fall rule of `pa_ppg.ptt`. Each beat is resampled to 100 points and z-scored.

**Outcomes per beat:**
- **Primary:** z = atanh(clip(r, −0.999, 0.999)), where r = Pearson correlation with the participant-site reference template.
- **Secondary:** |ln amp − median ln amp of the reference beats|, where amp = beat max − min of the band-passed PPG.

**Reference template.** The median of the z-scored beats from the **first half** of the participant's sitting record. Sitting beats are scored only from the second half.

**Predictors per beat** (computed over the same R–R window at 500 Hz):
- **Load L:** mean, range, SD and mean |dL/dt|.
- **IMU:** SD and mean |d/dt| of the acceleration magnitude; mean gyroscope magnitude.
- **Covariates:** HR = 60/RR and activity dummies.
- All continuous predictors are standardised within participant, using the training fold only.

**Primary analysis.**
- *Per participant and site:* 5-fold time-blocked CV. Each record is split into 5 contiguous blocks, and fold k holds out block k of every record.
- *Models (OLS):*
  - M0 = IMU + HR + activity;
  - M1 = M0 + load features.
- *Metric:* R²_cv = 1 − SSE_test / SST_test, pooled over folds. ΔR²_cv = R²_cv(M1) − R²_cv(M0).
- *Inference:* Wilcoxon signed-rank on participant ΔR²_cv; bootstrap CI.
- *Eligibility:* ≥ 300 scored beats and both walking and running present.

**Negative control.** Load circularly shifted by a random 30–120 s within each record (seed per record). ΔR²_cv should be ≤ about 0.

**Sensitivity analyses:**
- without HR;
- sitting excluded;
- a 3-fold blocked CV;
- an outcome of 1 − r instead of Fisher z.

**Interpretation limits.** NU are not Newtons. The association is not causal, and movement or physiology may confound it. The data are finger, not earlobe, and support no BP endpoint.

---

## Study 3: WF-PPG, how consistent is the pressure response? (heterogeneity vs sampling noise)

**Distinct contribution.** Earlier work estimated the *mean* participant association, sign counts, order/finger decompositions, nonlinearity and slope ICCs. It never separated true between-person and between-session (placement) heterogeneity from slope *estimation noise*, and never gave a prediction interval for a new wearer. This study does both.

**Hypotheses:**
- **H3.1 (primary):** the pooled within-session slope of ln(green amplitude) on pressure is < 0. Its 95 % prediction interval for a new person-session is reported, and a "consistent direction" is declared only if the upper PI bound is < 0.
- **H3.2 (primary descriptive):** the variance shares of true slope heterogeneity at person level (τ²_p) and session level (τ²_s), relative to the total.
- **H3.3 (secondary family, Holm over 4 μ tests):** the same for ln PI, rise time, width at 50 % and normalised area (green, wrist).
- **Negative control:** fingertip green ln amplitude regressed on *wrist* pressure. μ ≈ 0 and τ small are expected.
- **Exploratory relative BP:** see the gate below.

**Beats and sessions.**
- Reuses the beat table and the prior validity rules:
  - duration 330–1500 ms, green amplitude > 0;
  - pressure > 1 unit;
  - sessions with real pressure only (rule F1).
- An eligible session has ≥ 100 valid beats and within-session pressure IQR ≥ 5 units.

**Session slope.**
- OLS: feature ~ (pressure / 100) + time_min.
- SE by moving-block bootstrap (block = 20 beats, 1,000 resamples, seed 0).

**Model.** A three-level random-effects meta-analysis: b_is = μ + u_i + v_is + e_is, with u ~ N(0, τ²_p), v ~ N(0, τ²_s), e ~ N(0, SE²_is).
- Fitted by REML (numerical optimisation).
- Reported:
  - μ (Wald 95 % CI);
  - τ_p and τ_s, with participant-cluster bootstrap CIs (1,000);
  - I²_p and I²_s, using a typical within-study variance;
  - 95 % prediction interval μ ± 1.96·√(τ²_p + τ²_s + SE²_typ);
  - the share of persons with a negative BLUP.

**Test.** H3.1: Wald z-test of μ. Secondary: Holm over the 4 μ tests.

**Sensitivity analyses:**
- block size 10 or 40;
- quadratic time;
- excluding morphology class 3;
- pressure IQR ≥ 10 units;
- a two-level model (sessions as independent studies).

**Exploratory relative BP gate** (re-verified from the saved B2 tables; all criteria must hold):
- (a) more than one BP label per session, *or* labels time-aligned to the PPG they would be compared with;
- (b) within-person SD of SBP ≥ 8 mmHg;
- (c) no duplicated label sequences in the analysed set.

If the gate fails, the relative-BP objective is reported as **unsupported**, with the verified numbers, and no model is fitted.

---

## Phase 5 verification (all studies)

**Automated tests:**
- window construction;
- template construction (no overlap with scored sitting beats);
- blocked CV disjointness;
- standardisation fit on training data only;
- REML recovery on simulated slopes with known τ;
- label/outcome scrambling;
- counts.

**Independent recomputation.** Each primary endpoint is recomputed with a separate minimal script from the saved tables.
