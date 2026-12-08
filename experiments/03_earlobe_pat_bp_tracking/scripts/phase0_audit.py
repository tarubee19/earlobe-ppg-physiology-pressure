"""Phase 0 (part a): BP feasibility audit from the existing Auricle window tables (no raw waveforms needed).

Outputs results/phase0/*.csv and phase0_summary.json. Beat-level coverage of finger PAT needs the raw extraction
(part b, colab/run_extract_timing.sh), which is gated by the criteria written in docs/protocol_v1.md.
"""
import json, os
import numpy as np, pandas as pd

T = "data_derived/phase0_tables/"; OUT = "results/phase0"; os.makedirs(OUT, exist_ok=True)
rec = pd.read_csv(T + "records.csv"); seg = pd.read_csv(T + "segments.csv"); w = pd.read_csv(T + "windows30.csv")
pat = pd.read_csv(T + "pat_check.csv"); nop = pd.read_csv(T + "ear_no_pulse_records.csv").iloc[:, 0].tolist()

S = {}
rec["has_ecg"] = rec.channels.str.contains("ECG"); rec["has_finger"] = rec.channels.str.contains("PPG_Finger")
rec["has_all"] = rec.has_ear & rec.has_finger & rec.has_ecg & rec.has_cnap
S["records_total"] = len(rec); S["records_by_cohort"] = rec.cohort.value_counts().to_dict()
S["records_with_ecg_earPPG_fingerPPG_CNAP"] = int(rec.has_all.sum())
ncc = rec[(rec.cohort == "NCC") & rec.has_all & ~rec.record.isin(nop)]
S["ncc_records_usable_channels"] = len(ncc); S["ncc_participants"] = int(ncc.subject.nunique())
S["sampling_rate_hz"] = sorted(rec.fs.unique().tolist())

# --- ear PAT plausibility (existing ECG R-peak -> ear max-upslope check, one row per 30-s-ish probe) ---
p = pat[pat.record.isin(ncc.record)]
g = p.groupby("record").agg(pat=("pat_med_ms", "median"), iqr=("pat_iqr_ms", "median"))
S["ear_pat_records_plausible_150_400_iqr_lt60"] = int(((g.pat.between(150, 400)) & (g.iqr < 60)).sum())
S["ear_pat_records_probed"] = len(g)

# --- BP variation ---
w = w.merge(rec[["record", "cohort", "subject"]], on="record")
w = w[(w.cohort == "NCC") & w.record.isin(ncc.record)].copy()
ok = w[(w.cal_cov >= 0.8) & w.sbp_med_beats.notna() & w.dbp_med_beats.notna()].copy()
ok["act_name"] = ok.activity.map({0: "rest", 1: "breath_hold", 2: "valsalva", 3: "exercise", 4: "cold_pressor", 9: "unlabelled"})
ps = ok.groupby("subject").agg(n=("sbp_med_beats", "size"), sbp_sd=("sbp_med_beats", "std"), dbp_sd=("dbp_med_beats", "std"))
ps.to_csv(f"{OUT}/within_participant_bp_sd_30s_windows.csv")
S["bp_windows_30s"] = len(ok); S["bp_participants"] = int(ps.shape[0])
S["within_participant_sbp_sd_median"] = float(ps.sbp_sd.median()); S["within_participant_sbp_sd_min"] = float(ps.sbp_sd.min())
S["within_participant_dbp_sd_median"] = float(ps.dbp_sd.median())
S["participants_sbp_sd_ge_8"] = int((ps.sbp_sd >= 8).sum())

# --- cold-pressor baseline / stimulus / recovery (windows of 30 s tied to segment times) ---
rows = []
sg = seg[(seg.activity == 4)].merge(rec[["record", "cohort", "subject"]], on="record")
sg = sg[sg.record.isin(ncc.record)]
for _, s in sg.iterrows():
    rw = ok[ok.record == s.record]
    def med(lo, hi, col):
        m = rw[(rw.start_s >= lo) & (rw.end_s <= hi)][col]
        return m.median() if len(m) else np.nan
    base_s = med(s.start_s - 60, s.start_s, "sbp_med_beats"); base_d = med(s.start_s - 60, s.start_s, "dbp_med_beats")
    cpt_s = med(s.start_s, s.end_s, "sbp_med_beats"); cpt_d = med(s.start_s, s.end_s, "dbp_med_beats")
    rec_s = med(s.end_s, s.end_s + 60, "sbp_med_beats"); rec_d = med(s.end_s, s.end_s + 60, "dbp_med_beats")
    rows.append(dict(record=s.record, subject=s.subject, onset_s=s.start_s, base_sbp=base_s, cpt_sbp=cpt_s, rec_sbp=rec_s,
                     base_dbp=base_d, cpt_dbp=cpt_d, rec_dbp=rec_d))
E = pd.DataFrame(rows); E.to_csv(f"{OUT}/cpt_episode_bp.csv", index=False)
E["d_sbp_cpt"] = E.cpt_sbp - E.base_sbp; E["d_sbp_rec"] = E.rec_sbp - E.cpt_sbp
E["d_dbp_cpt"] = E.cpt_dbp - E.base_dbp
S["cpt_episodes"] = len(E); S["cpt_episodes_with_base_cpt_rec_sbp"] = int(E[["base_sbp", "cpt_sbp", "rec_sbp"]].notna().all(axis=1).sum())
S["cpt_participants_complete"] = int(E.dropna(subset=["base_sbp", "cpt_sbp", "rec_sbp"]).subject.nunique())
S["cpt_mean_dSBP_stim_vs_base"] = float(E.d_sbp_cpt.mean()); S["cpt_mean_dDBP_stim_vs_base"] = float(E.d_dbp_cpt.mean())
S["cpt_mean_dSBP_recovery_vs_stim"] = float(E.d_sbp_rec.mean())
pc = E.groupby("subject").d_sbp_cpt.mean()
S["cpt_participants_dSBP_gt_5"] = int((pc > 5).sum()); S["cpt_participants_n"] = int(pc.shape[0])
ok.groupby("act_name").agg(n=("sbp_med_beats", "size"), sbp_mean=("sbp_med_beats", "mean"), sbp_sd=("sbp_med_beats", "std")).to_csv(f"{OUT}/bp_by_activity.csv")
json.dump(S, open(f"{OUT}/phase0_summary.json", "w"), indent=1, default=float)
print(json.dumps(S, indent=1, default=float))
