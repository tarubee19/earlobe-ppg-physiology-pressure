"""Study 1 analysis (protocol v1.0): earlobe vs finger PPG amplitude responses, Auricle.

    python -m earlobe_ppg.study1_analysis --windows results/study1_auricle/study1_windows.csv.gz --out results/study1_auricle
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .stats import holm, one_sample, rmcorr

MORPH = ["rise_ms", "width50_ms", "area_norm", "peak_frac"]


def prepare(W, tag="t85", amp="amp"):
    W = W[W.kind.isin(["episode", "sham"]) & ~W.window.astype(str).str.startswith("excluded")].copy()
    p = W.record.str.split("_", expand=True)
    W["cohort"], W["participant"], W["session"] = p[0], p[0] + "_" + p[1], p[2].astype(int)
    col = (lambda site, w: f"{site}_{w}_{amp}_{tag}") if amp == "amp" else (lambda site, w: f"{site}_{w}_amp_p95p5")
    for site in ("ear", "finger"):
        a, b = W.get(col(site, "S")), W.get(col(site, "B"))
        W[f"dlog_{site}"] = np.log(a.where(a > 0)) - np.log(b.where(b > 0))
        for f in MORPH:
            W[f"d_{f}_{site}"] = W.get(f"{site}_S_{f}_{tag}") - W.get(f"{site}_B_{f}_{tag}")
    W["D"] = W.dlog_ear - W.dlog_finger
    for f in MORPH:
        W[f"D_{f}"] = W[f"d_{f}_ear"] - W[f"d_{f}_finger"]
    ok = W.bp_S_map_ok.astype(str).eq("True") & W.bp_B_map_ok.astype(str).eq("True")
    W["dMAP"] = (W.bp_S_map - W.bp_B_map).where(ok)
    return W


def participant_values(W, col, activity, window, cohort="NCC", extra=None):
    d = W[(W.cohort == cohort) & (W.activity_name == activity) & (W.window == window)]
    if extra is not None:
        d = extra(d)
    d = d.dropna(subset=[col])
    s = d.groupby(["participant", "session"])[col].mean().reset_index()
    return s.groupby("participant")[col].mean()


def run(W, out: Path):
    res = {}
    # counts / exclusions for the primary episode set
    cp = W[(W.cohort == "NCC") & (W.activity_name == "cold_pressor") & (W.window == "cpt_30_90")]
    res["primary_counts"] = dict(episodes=int(len(cp)), episodes_valid=int(cp.D.notna().sum()),
                                 ear_missing=int(cp.dlog_ear.isna().sum()), finger_missing=int(cp.dlog_finger.isna().sum()),
                                 participants_valid=int(cp.dropna(subset=["D"]).participant.nunique()))
    # primary
    Dp = participant_values(W, "D", "cold_pressor", "cpt_30_90")
    res["primary"] = one_sample(Dp)
    res["primary_components"] = {s: one_sample(participant_values(W, f"dlog_{s}", "cold_pressor", "cpt_30_90"))
                                 for s in ("ear", "finger")}
    # secondary S1
    s1 = []
    for act in ("breath_hold", "valsalva", "exercise"):
        r = one_sample(participant_values(W, "D", act, "whole"), n_boot=2000)
        r.update(activity=act, ear_mean=float(participant_values(W, "dlog_ear", act, "whole").mean()),
                 finger_mean=float(participant_values(W, "dlog_finger", act, "whole").mean()))
        s1.append(r)
    s1 = pd.DataFrame(s1)
    s1["p_holm"] = holm(s1.p)
    # secondary S2 morphology (cold pressor)
    s2 = []
    for f in MORPH:
        r = one_sample(participant_values(W, f"D_{f}", "cold_pressor", "cpt_30_90"), n_boot=2000)
        r.update(feature=f, ear_mean=float(participant_values(W, f"d_{f}_ear", "cold_pressor", "cpt_30_90").mean()),
                 finger_mean=float(participant_values(W, f"d_{f}_finger", "cold_pressor", "cpt_30_90").mean()))
        s2.append(r)
    s2 = pd.DataFrame(s2)
    s2["p_holm"] = holm(s2.p)
    # negative control (sham)
    Ds = participant_values(W, "D", "sham", "sham_30_90")
    res["sham"] = one_sample(Ds, n_boot=2000)
    both = pd.concat([Dp.rename("cpt"), Ds.rename("sham")], axis=1).dropna()
    res["cpt_minus_sham"] = one_sample(both.cpt - both.sham, n_boot=2000)
    # exploratory: time course, HF cohort, BP coupling
    exp = {}
    for wname in ("cpt_0_30", "cpt_90_180", "cpt_60_180"):
        exp[f"cpt_{wname}"] = one_sample(participant_values(W, "D", "cold_pressor", wname), n_boot=2000)
    for act in ("breath_hold", "valsalva", "exercise"):
        exp[f"HF_{act}"] = one_sample(participant_values(W, "D", act, "whole", cohort="HFC"), n_boot=2000)
    bp = {}
    pm = W[(W.cohort == "NCC") & (W.activity_name == "cold_pressor") & (W.window == "cpt_30_90")]
    pmap = pm.groupby("participant")[["dMAP", "dlog_ear", "dlog_finger"]].mean().dropna()
    from scipy.stats import spearmanr
    for s in ("ear", "finger"):
        rr = spearmanr(pmap.dMAP, pmap[f"dlog_{s}"])
        bp[f"cpt_across_participants_spearman_{s}"] = dict(rho=float(rr.statistic), p=float(rr.pvalue), n=len(pmap))
    E = W[(W.cohort == "NCC") & (W.kind == "episode") & (W.window.isin(["whole", "cpt_30_90"]))].dropna(subset=["dMAP"])
    rm = {s: rmcorr(E, "dMAP", f"dlog_{s}", "participant") for s in ("ear", "finger")}
    rng = np.random.default_rng(0)
    subs = E.participant.unique()
    diffs = []
    for _ in range(2000):
        pick = rng.choice(subs, len(subs))
        Eb = pd.concat([E[E.participant == s].assign(participant=f"{s}_{j}") for j, s in enumerate(pick)])
        diffs.append(rmcorr(Eb, "dMAP", "dlog_ear", "participant")["r"] - rmcorr(Eb, "dMAP", "dlog_finger", "participant")["r"])
    bp["rmcorr"] = rm
    bp["rmcorr_ear_minus_finger"] = dict(diff=rm["ear"]["r"] - rm["finger"]["r"],
                                        ci_lo=float(np.percentile(diffs, 2.5)), ci_hi=float(np.percentile(diffs, 97.5)))
    exp["bp_coupling"] = bp
    res["exploratory"] = exp
    s1.to_csv(out / "secondary_S1_maneuvers.csv", index=False)
    s2.to_csv(out / "secondary_S2_morphology.csv", index=False)
    Dp.rename("D").to_csv(out / "participant_D_cpt.csv")
    return res


def sensitivity(Wraw, out: Path):
    rows = []
    specs = [("t90", dict(tag="t90"), None, "cpt_30_90"), ("no_template_filter", dict(tag="tnone"), None, "cpt_30_90"),
             ("amp_p95p5", dict(amp="p95p5"), None, "cpt_30_90"),
             ("first_session", {}, lambda d: d[d.session == d.groupby("participant").session.transform("min")], "cpt_30_90"),
             ("rest_preceded", {}, lambda d: d[d.prev_code == 0], "cpt_30_90"),
             ("window_60_180", {}, None, "cpt_60_180")]
    for name, kw, extra, win in specs:
        W = prepare(Wraw, **kw)
        r = one_sample(participant_values(W, "D", "cold_pressor", win, extra=extra), n_boot=2000)
        rows.append(dict(analysis=name, **r))
    S = pd.DataFrame(rows)
    S.to_csv(out / "sensitivity_primary.csv", index=False)
    return S


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--windows", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    Wraw = pd.read_csv(a.windows, low_memory=False)
    W = prepare(Wraw)
    W.to_csv(out / "analysis_table.csv.gz", index=False, float_format="%.6g")
    res = run(W, out)
    S = sensitivity(Wraw, out)
    (out / "results.json").write_text(json.dumps(res, indent=1, default=float))
    print(json.dumps({k: res[k] for k in ("primary_counts", "primary", "primary_components", "sham", "cpt_minus_sham")},
                     indent=1, default=float))
    print(pd.read_csv(out / "secondary_S1_maneuvers.csv").round(4).to_string())
    print(pd.read_csv(out / "secondary_S2_morphology.csv").round(4).to_string())
    print(S.round(4).to_string())
    print(json.dumps(res["exploratory"], indent=1, default=float)[:3000])


if __name__ == "__main__":
    main()
