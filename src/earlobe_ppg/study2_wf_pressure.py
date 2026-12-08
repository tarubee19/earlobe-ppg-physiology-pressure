"""Study 3 (protocol v1.0): heterogeneity of within-session pressure slopes in WF-PPG, plus the exploratory BP gate.

Input: the beat table and session audit derived in pressure_response_reliability_ppg (validity rules reused verbatim).
    python -m earlobe_ppg.study2_wf_pressure --prr ../pressure_response_reliability_ppg --out results/study2_wf_pressure
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from .hetero import fit

ZERO_EPS = 1.0
FEATURES = {  # name: (column, transform)
    "log_amp": ("wG_amp", "log"),
    "log_pi": ("wG_pi", "log"),
    "rise_ms": ("wG_rise_ms", None),
    "width50_ms": ("wG_width50_ms", None),
    "area_norm": ("wG_area_norm", None),
    "finger_log_amp": ("fG_amp", "log"),
}
PRIMARY = "log_amp"
SECONDARY = ["log_pi", "rise_ms", "width50_ms", "area_norm"]


def load(prr: Path):
    B = pd.read_csv(prr / "data/derived/wf_beats_mw.csv.gz", dtype={"subject": str})
    A = pd.read_csv(prr / "data/derived/session_audit.csv", dtype={"subject": str})
    A["pressure_missing"] = (A.pressure_n_unique <= 1) | (A.frac_pressure_le0 >= 0.95) | \
        ((A.pressure_p95.abs() <= ZERO_EPS) & (A.pressure_p05.abs() <= ZERO_EPS))
    B = B.merge(A[["subject", "session", "pressure_missing"]], on=["subject", "session"], how="left")
    B["valid_w"] = B.wG_dur_ms.between(330, 1500) & (B.wG_amp > 0) & np.isfinite(B.pressure)
    B["valid_p"] = B.valid_w & (B.pressure > ZERO_EPS) & ~B.pressure_missing.fillna(True)
    B["finger_valid"] = B.fG_dur_ms.between(330, 1500) & (B.fG_amp > 0) & (B.finger_t.astype(str) != "3")
    return B


def feature_values(g, name):
    col, tr = FEATURES[name]
    v = g[col].astype(float)
    if tr == "log":
        v = np.log(v.where(v > 0))
    return v


def session_slope(g, name, block=20, n_boot=1000, seed=0, quad_time=False, drop_class3=False):
    if drop_class3:
        g = g[g.wrist_t.astype(str) != "3"]
    if name == "finger_log_amp":
        g = g[g.finger_valid]
    y = feature_values(g, name).to_numpy()
    p = g.pressure.to_numpy() / 100.0
    t = g.t_s.to_numpy() / 60.0
    m = np.isfinite(y) & np.isfinite(p) & np.isfinite(t)
    y, p, t = y[m], p[m], t[m]
    n = len(y)
    if n < 100:
        return None
    cols = [np.ones(n), p, t] + ([t ** 2] if quad_time else [])
    X = np.column_stack(cols)
    b = np.linalg.lstsq(X, y, rcond=None)[0][1]
    rng = np.random.default_rng(seed)
    nb = int(np.ceil(n / block))
    starts_all = np.arange(0, n - block + 1)
    bs = np.empty(n_boot)
    for k in range(n_boot):
        st = rng.choice(starts_all, nb)
        idx = (st[:, None] + np.arange(block)[None, :]).ravel()[:n]
        bs[k] = np.linalg.lstsq(X[idx], y[idx], rcond=None)[0][1]
    return dict(slope=float(b), se=float(bs.std(ddof=1)), n_beats=int(n),
                p_iqr=float(np.subtract(*np.percentile(p * 100, [75, 25]))))


def session_table(B, name, min_iqr=5.0, **kw):
    V = B[B.valid_p]
    rows = []
    for (s, ss), g in V.groupby(["subject", "session"]):
        g = g.sort_values("t_s")
        if len(g) < 100 or np.subtract(*np.percentile(g.pressure, [75, 25])) < min_iqr:
            continue
        r = session_slope(g, name, **kw)
        if r is not None and r["se"] > 0:
            rows.append(dict(subject=s, session=ss, feature=name, **r))
    return pd.DataFrame(rows)


def analyse(T, n_boot_cluster=1000, seed=0, two_level=False):
    R = fit(T.slope, T.se, T.subject, two_level=two_level)
    if n_boot_cluster and not two_level:
        rng = np.random.default_rng(seed)
        subs = T.subject.unique()
        tp, ts = [], []
        for _ in range(n_boot_cluster):
            pick = rng.choice(subs, len(subs))
            parts = [T[T.subject == s].assign(subject=f"{s}_{j}") for j, s in enumerate(pick)]
            Tb = pd.concat(parts)
            try:
                rb = fit(Tb.slope, Tb.se, Tb.subject)
                tp.append(rb["tau_p"]); ts.append(rb["tau_s"])
            except np.linalg.LinAlgError:
                pass
        R.update(tau_p_lo=float(np.percentile(tp, 2.5)), tau_p_hi=float(np.percentile(tp, 97.5)),
                 tau_s_lo=float(np.percentile(ts, 2.5)), tau_s_hi=float(np.percentile(ts, 97.5)), n_boot_ok=len(tp))
    from scipy.stats import norm
    R["p"] = float(2 * norm.sf(abs(R["z"])))
    R["n_sessions_neg"] = int((T.slope < 0).sum())
    return R


def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    adj = np.empty_like(p)
    run = 0
    for r, i in enumerate(o):
        run = max(run, min(1.0, (len(p) - r) * p[i]))
        adj[i] = run
    return adj


def bp_gate(prr: Path):
    T = pd.read_csv(prr / "experiments/phase0/b2_bp_table_nonduplicated.csv", dtype={"subject": str})
    out = dict(n_rows=len(T), columns=list(T.columns))
    sb = [c for c in T.columns if "sys" in c.lower() or c.lower() in ("sbp",)]
    db = [c for c in T.columns if "dia" in c.lower() or c.lower() in ("dbp",)]
    if sb:
        s = T.groupby("subject")[sb[0]]
        out.update(sbp_col=sb[0], within_sd_sbp_median=float(s.std().median()), n_subjects=int(T.subject.nunique()),
                   labels_per_session=float(T.groupby(["subject", "session"]).size().mean()) if "session" in T else None)
    if db:
        out.update(within_sd_dbp_median=float(T.groupby("subject")[db[0]].std().median()))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prr", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    prr, out = Path(a.prr), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    B = load(prr)
    res, tabs = [], []
    for name in [PRIMARY] + SECONDARY + ["finger_log_amp"]:
        T = session_table(B, name)
        tabs.append(T)
        R = analyse(T)
        res.append(dict(feature=name, analysis="primary_spec", **R))
    S = pd.concat(tabs)
    S.to_csv(out / "session_slopes.csv", index=False)
    Rdf = pd.DataFrame(res)
    sec = Rdf.feature.isin(SECONDARY)
    Rdf.loc[sec, "p_holm_secondary"] = holm(Rdf.loc[sec, "p"])
    Rdf.to_csv(out / "heterogeneity_main.csv", index=False)
    # sensitivity (primary feature)
    sens = []
    for tag, kw, mi, two in [("block10", dict(block=10), 5, False), ("block40", dict(block=40), 5, False),
                             ("quad_time", dict(quad_time=True), 5, False), ("no_class3", dict(drop_class3=True), 5, False),
                             ("iqr10", {}, 10, False), ("two_level", {}, 5, True)]:
        T = session_table(B, PRIMARY, min_iqr=mi, **kw)
        R = analyse(T, n_boot_cluster=0 if two else 300, two_level=two)
        sens.append(dict(analysis=tag, feature=PRIMARY, **R))
    pd.DataFrame(sens).to_csv(out / "heterogeneity_sensitivity.csv", index=False)
    g = bp_gate(prr)
    (out / "bp_gate.json").write_text(json.dumps(g, indent=1, default=str))
    print(Rdf[["feature", "mu", "se_mu", "p", "tau_p", "tau_s", "I2_person", "I2_session", "pi_lo", "pi_hi",
               "n_sessions", "n_persons", "frac_persons_blup_neg"]].round(4).to_string())
    print(pd.DataFrame(sens)[["analysis", "mu", "tau_p", "tau_s", "pi_lo", "pi_hi", "n_sessions"]].round(4).to_string())
    print(json.dumps(g, indent=1, default=str)[:1500])


if __name__ == "__main__":
    main()
