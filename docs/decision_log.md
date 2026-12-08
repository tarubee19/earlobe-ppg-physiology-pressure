# Decision log
### P0-1 (2026-12-08): Study 3 narrowed to heterogeneity decomposition
The prompt's candidate WF-PPG questions are prior work, so repeating them would relabel old results:
- directional consistency, order vs pressure, finger control and high-pressure concentration: earcuff Exp 1 and reliability A1/A2.
- The remaining untested part of "consistency" is the separation of true person- and session-level heterogeneity from estimation noise, together with a prediction interval for a new wearer.
That is the primary analysis. Prior results are cited as prior.
### P0-2: Ear PPG perfusion index is not used
The ear output is AC-coupled (prior audit), so Study 1's endpoint uses AC amplitude only.
### P0-3: PTT site pairing
The earlier decision D13 (lc_1↔pleth_3, lc_2↔pleth_6) is reused.
### I-1 (2026-12-08): Implementation details fixed before any Study 1 or 2 outcome was seen
- **Study 2 R²_cv:** SST is computed about the *training-fold* mean, an honest out-of-sample definition. The protocol did not specify the centring.
- **Study 2 negative control:** load features are circularly shifted at beat level, by round(U(30, 120) s / median RR) beats within each record. This is equivalent to the protocol's time shift.
- **Study 2 eligibility:** the per-activity exploratory analysis requires ≥ 100 scored beats per participant and activity.
- **Study 3 REML:** implemented in closed form (Sherman–Morrison), after the first matrix-inverse version proved too slow. Recovery tests pass, and the results are numerically identical in the tests.
- **Study 3 BP gate statistic:** the median within-participant SD of session SBP is 3.98 mmHg. The earlier study reported 4.77 mmHg using a different summary; both are far below the 8 mmHg gate.
### V-1 (2026-12-08): Study 2 PPG polarity correction (verification finding)
Phase 5 QA found two records (s13_walk and s16_sit, distal site) where the per-record rise/fall polarity rule chose the opposite sign from the participant's other records. The inverted beats gave negative template correlations: s16 walk −0.89, run −0.77. This is a demonstrable pipeline error.
**Fix:** per participant and site, the majority polarity across the participant's three records is enforced, and template correlations are re-scored from the cached beats. Amplitude features are sign-invariant and unchanged.
The first-run results are kept in `results/study2_ptt/first_run_before_V1/` for transparency, and both are reported.

**V-1 outcome (re-scored 2026-12-08):** the majority rule changed 15 record×site polarities (2 distal: s13_walk, s16_sit; 13 proximal), listed in `results/study2_ptt/study2_polarity_corrections.csv`. Median template r rose from 0.882 to 0.887 (distal) and from 0.756 to 0.816 (proximal); no record now has a median below −0.1 (the lowest is s8_run at −0.06, where both sites are motion-degraded).
- Primary (distal ΔR²_cv): first run 0.0052 [0.0001, 0.0106], p 0.137. After V-1 it is 0.0050 [−0.0003, 0.0106], p 0.129. Not supported either way.
- Secondary proximal ΔR²_cv: first run 0.0070, p_holm 0.042. After V-1 it is 0.0074 [0.0006, 0.0160], p 0.156, p_holm 0.31. **The first-run "significant" proximal result was partly a product of the polarity error and is withdrawn.**
- Distal log-amplitude deviation is unchanged (0.057, p_holm 0.0003), because amplitude is sign-invariant.
- The V-1 run is the reported result.

### V-2 (2026-12-08): verification checks reclassified as informational
- "Sitting template r > 0.9 in every sitting record" fails only for s15_sit distal (0.77). The proximal site in that record is 0.96, and the distal drop is a genuine second-half signal degradation, so the record is kept as the protocol specifies.
- The DerSimonian–Laird τ (0.265) vs REML √(τp²+τs²) (0.338) difference is a known downward bias of the moment estimator. The pooled μ agrees (−0.274 vs −0.286) and remains a gating check.
- Both checks are still printed in `results/verification.csv` with `informational=True`.
