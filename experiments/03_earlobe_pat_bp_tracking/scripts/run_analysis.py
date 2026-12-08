"""Run Phases 0b-4 (protocol v1.0) on the extracted beat tables.  python scripts/run_analysis.py --root <extract dir> --out results"""
import argparse, json, os, sys
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from auricle_pat import windows as W, models as M, evaluate as E

ap = argparse.ArgumentParser(); ap.add_argument("--root", required=True); ap.add_argument("--out", default="results")
ap.add_argument("--force", action="store_true", help="continue past a failed go/no-go gate (report only)")
a = ap.parse_args()
out = a.out; [os.makedirs(f"{out}/{s}", exist_ok=True) for s in ("phase0", "phase1", "phase2", "phase3", "phase4")]
R = {}

B, bp, seg = W.load(a.root)
Bf = W.flag_valid(B)
Wd = W.build_windows(Bf, bp, seg)
Wd.to_csv(f"{out}/phase1/windows.csv.gz", index=False)
summ = json.load(open(f"{out}/phase0/phase0_summary.json"))
g = E.gates(Wd)
g.update(G1_pass=summ["records_with_ecg_earPPG_fingerPPG_CNAP"] == summ["records_total"],
         G2_pass=summ["participants_sbp_sd_ge_8"] >= 30, G3_pass=summ["cpt_participants_complete"] >= 25)
g["go"] = bool(g["go"] and g["G1_pass"] and g["G2_pass"] and g["G3_pass"])
g["records_extracted"] = int(B.record.nunique()); g["beats"] = int(len(B)); g["bp_eligible_windows"] = int(len(Wd))
g["participants_with_windows"] = int(Wd.subject.nunique())
g["beat_valid_fraction"] = {s: float(Bf[f"valid_{s}"].mean()) for s in ("ear", "fin", "diff")}
g["median_PAT_ms"] = {s: float(Bf[f"pat_{s}"].median()) for s in ("ear", "fin", "diff")}
json.dump(g, open(f"{out}/phase0/phase0b_gates.json", "w"), indent=1)
print(json.dumps(g, indent=1))
if not g["go"] and not a.force:
    sys.exit("GO/NO-GO FAILED: stopping before BP modelling (protocol v1.0). Re-run with --force only to report the audit.")

# ---------------- Phase 1 QC ----------------
lg = pd.read_csv(f"{a.root}/extract_log.csv") if os.path.exists(f"{a.root}/extract_log.csv") else pd.DataFrame()
q1 = dict(hr_ecg_vs_cnap_median_abs_bpm_median=float(lg.hr_ecg_vs_cnap_median_abs_bpm.median()) if len(lg) else None,
          hr_ecg_vs_cnap_records_within_3bpm=int((lg.hr_ecg_vs_cnap_median_abs_bpm <= 3).sum()) if len(lg) else None,
          records_logged=len(lg), records_ok=int((lg.status == "ok").sum()) if len(lg) else None)
dwin = {s: W.select(Wd, s) for s in ("ear", "fin")}
for s_ in ("ear", "fin"):
    q1[f"timing_precision_{s_}"] = E.split_half(dwin[s_], s_)
    q1[f"valid_beat_fraction_by_participant_median_{s_}"] = float(Bf.groupby("record")[f"valid_{s_}"].mean().median())
    q1[f"windows_with_enough_valid_beats_{s_}"] = int(len(dwin[s_])); q1[f"participants_{s_}"] = int(dwin[s_].subject.nunique())
q1["bp_alignment"] = "single synchronous acquisition; CNAP lag explored at +/-5 s in phase4/sensitivity"
json.dump(q1, open(f"{out}/phase1/phase1_qc.json", "w"), indent=1, default=float)
pd.DataFrame(dict(participant=Wd.groupby("subject").size().index, windows=Wd.groupby("subject").size().values)).to_csv(f"{out}/phase1/windows_per_participant.csv", index=False)

# ---------------- Phase 2 ----------------
rows = []
for s in W.SITES:
    d = W.select(Wd, s)
    for y in ("sbp", "dbp"):
        r = M.fit(d, f"B_{s}", y); r["site"] = s; rows.append(r)
P = pd.DataFrame(rows); P["p_holm"] = M.holm(P.within_p.to_numpy())
P.to_csv(f"{out}/phase2/primary_within_between.csv", index=False)
R["primary"] = P[["site", "y", "n_win", "n_part", "within", "within_lo", "within_hi", "within_p", "p_holm", "fe_slope", "fe_lo", "fe_hi",
                  "between", "between_p", "rho_median", "frac_rho_neg", "re"]].round(4).to_dict("records")

sec = []
for s in ("ear", "diff"):
    d = W.select(Wd, s)
    for ph in ("cpt_baseline", "cpt_stimulus", "cpt_recovery", "rest", "exercise"):
        r = M.fit(d[d.phase == ph], f"B_{s}", "sbp", n_boot=500); r.update(site=s, phase=ph); sec.append(r)
pd.DataFrame(sec).to_csv(f"{out}/phase2/per_phase_slopes.csv", index=False)
adj = []
for s in W.SITES:
    d = W.select(Wd, s)
    for y in ("sbp", "dbp"):
        r = E.adj_slope(d, f"B_{s}", y); r.update(site=s, y=y); adj.append(r)
pd.DataFrame(adj).to_csv(f"{out}/phase2/hr_phase_adjusted_slopes.csv", index=False)
R["adjusted"] = pd.DataFrame(adj).round(4).to_dict("records")

# H1: within-person variation of ear PAT, and phase effect
d = W.select(Wd, "ear").dropna(subset=["B_ear"])
sd = d.groupby("subject").B_ear.std()
R["H1_within_sd_median_ms"] = float(sd.median()); R["H1_frac_participants_sd_ge_10"] = float((sd >= 10).mean())
dd = d[d.phase.isin(["rest", "cpt_baseline", "cpt_stimulus", "cpt_recovery", "exercise", "valsalva", "breath_hold"])]
m = smf.mixedlm("B_ear ~ C(phase, Treatment('rest'))", dd, groups=dd.subject).fit(reml=True)
H = pd.DataFrame(dict(coef=m.params, se=m.bse, p=m.pvalues)).drop(index=["Intercept", "Group Var"], errors="ignore")
H["p_holm"] = M.holm(H.p.to_numpy()); H.to_csv(f"{out}/phase2/H1_phase_effects_ear_pat.csv")

# ---------------- Phase 3 ----------------
rows = []; mad_rows = []
for s in W.SITES:
    d = W.select(Wd, s); dD = d[d.D_ok]
    for est, dd_, tag in (("A", d, "all_windows"), ("B", d, "all_windows"), ("C", d, "all_windows"), ("B", dD, "abstain_D"),
                          ("A", dD, "common_D_set"), ("B", dD, "common_D_set"), ("C", dD, "common_D_set")):
        r = M.fit(dd_, f"{est}_{s}", "sbp", n_boot=1000)
        r.update(site=s, estimator=("D" if tag == "abstain_D" else est), set=tag,
                 median_window_mad=float(dd_[f"mad_{est}_{s}"].median()), windows_retained=len(dd_),
                 coverage_windows=len(dd_) / len(Wd), participants_retained=int(dd_.subject.nunique()))
        rows.append(r)
    dd2 = dD.dropna(subset=[f"mad_A_{s}", f"mad_B_{s}", f"mad_C_{s}"])
    for est in ("B", "C"):
        v = dd2[dd2[f"mad_A_{s}"] > 0]
        ratio = (v[f"mad_{est}_{s}"].clip(lower=0.1) / v[f"mad_A_{s}"].clip(lower=0.1)).groupby(v.subject).median()
        m_, lo, hi = M.boot_mean(np.log(ratio.to_numpy()))
        mad_rows.append(dict(site=s, estimator=est, mad_ratio_vs_A=float(np.exp(m_)), lo=float(np.exp(lo)), hi=float(np.exp(hi)),
                             reduction_pct=float(100 * (1 - np.exp(m_))), n_part=len(ratio)))
    for est in ("B", "C"):
        bd = M.boot_diff(dD, f"{est}_{s}", f"A_{s}", "sbp"); bd.update(site=s, comparison=f"{est}-A within-slope", set="common_D_set"); mad_rows.append(bd)
P3 = pd.DataFrame(rows); P3.to_csv(f"{out}/phase3/estimator_comparison.csv", index=False)
pd.DataFrame(mad_rows).to_csv(f"{out}/phase3/timing_stability_and_slope_differences.csv", index=False)

mc = pd.concat([E.matched_coverage(W.select(Wd, s_), s_) for s_ in W.SITES]); mc.to_csv(f"{out}/phase3/matched_coverage_abstention.csv", index=False)

# ---------------- Phase 4 ----------------
L = {}
for s in W.SITES:
    d = W.select(Wd, s)
    t, comp, info = E.lopo(d, f"B_{s}"); t.to_csv(f"{out}/phase4/lopo_{s}.csv", index=False)
    L[s] = dict(comparisons=comp, info=info)
R["lopo"] = L
S = E.sensitivity(B, bp, seg, "ear"); S.to_csv(f"{out}/phase4/sensitivity_ear_sbp.csv", index=False)
R["influence"] = {s: E.influence(W.select(Wd, s), f"B_{s}") for s in W.SITES}
json.dump(R, open(f"{out}/results.json", "w"), indent=1, default=float)
print("DONE")
