"""Phase 0b gates, adjusted slopes (H4), held-out participant evaluation (H5), sensitivity and influence (protocol v1.0)."""
import numpy as np, pandas as pd
from . import windows as W, models as M


# ---------------- Phase 0b ----------------
def gates(Wd):
    out = {}
    for s in ("ear", "fin"):
        d = Wd[Wd[f"n_valid_{s}"] >= W.CFG["min_valid"]]
        n = d.groupby("subject").size()
        out[f"{s}_participants_ge30_windows"] = int((n >= 30).sum())
        out[f"{s}_windows"] = int(len(d))
        out[f"{s}_median_window_MAD_B_ms"] = float(d[f"mad_B_{s}"].median()) if len(d) else np.nan
    out["G4_ear_pass"] = out["ear_participants_ge30_windows"] >= 30
    out["G5_fin_pass"] = out["fin_participants_ge30_windows"] >= 30
    out["G6_pass"] = bool(out["ear_median_window_MAD_B_ms"] <= 15 and out["fin_median_window_MAD_B_ms"] <= 15)
    out["go"] = bool(out["G4_ear_pass"] and out["G5_fin_pass"] and out["G6_pass"])
    return out


# ---------------- adjusted slope (H4) ----------------
def adj_slope(d, x, y, covars=("hr",), phase=True, n_boot=1000, seed=0):
    q = d[["subject", x, y, *covars, "phase"]].dropna().copy()
    q["x"] = q[x] / M.UNIT
    cols = ["x", *covars]
    if phase:
        P = pd.get_dummies(q.phase, prefix="ph", drop_first=False, dtype=float)
        P = P.drop(columns=[c for c in P if c == "ph_rest"], errors="ignore")
        q = pd.concat([q, P], axis=1); cols += list(P.columns)
    Z = q[cols + [y]].copy()
    Z = Z - Z.groupby(q.subject).transform("mean")                    # participant-demeaned (fixed effects)
    Z["pid"] = q.subject.to_numpy()
    def est(ZZ):
        X = ZZ[cols].to_numpy(); yy = ZZ[y].to_numpy()
        return np.linalg.lstsq(X, yy, rcond=None)[0][0]
    b0 = est(Z)
    rng = np.random.default_rng(seed); ids = Z.pid.unique(); grp = {i: g for i, g in Z.groupby("pid")}
    bs = [est(pd.concat([grp[i] for i in rng.choice(ids, len(ids))])) for _ in range(n_boot)]
    return dict(slope=float(b0), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5)), n_win=len(q), n_part=len(ids))


# ---------------- held-out participants (H5) ----------------
def lopo(d, x, y="sbp", seed=0, n_boot=2000):
    q = d[["record", "subject", "t0", "activity", "phase", "hr", y, x]].dropna().sort_values(["record", "t0"]).copy()
    ref = q[q.activity.isin([0, 9])].groupby("record").head(1).set_index("record")
    q = q[q.record.isin(ref.index)]
    q["dy"] = q[y].to_numpy() - ref.loc[q.record, y].to_numpy()
    q["dx"] = (q[x].to_numpy() - ref.loc[q.record, x].to_numpy()) / M.UNIT
    q["dhr"] = q.hr.to_numpy() - ref.loc[q.record, "hr"].to_numpy()
    q = q[q.t0.to_numpy() != ref.loc[q.record, "t0"].to_numpy()]
    P = pd.get_dummies(q.phase, prefix="ph", dtype=float)
    P = P.drop(columns=[c for c in P if c == "ph_rest"], errors="ignore")
    sets = {"zero_change": [], "HR": ["dhr"], "phase": list(P.columns), "HR+phase": ["dhr", *P.columns], "PAT": ["dx"],
            "PAT+HR+phase": ["dx", "dhr", *P.columns], "PAT+HR": ["dx", "dhr"]}
    Q = pd.concat([q.reset_index(drop=True), P.reset_index(drop=True)], axis=1)
    pred = {k: np.zeros(len(Q)) for k in sets}
    for sid in Q.subject.unique():
        te = (Q.subject == sid).to_numpy(); tr = ~te
        for k, cols in sets.items():
            if not cols:
                continue
            Xtr = np.c_[np.ones(tr.sum()), Q.loc[tr, cols].to_numpy()]
            beta = np.linalg.lstsq(Xtr, Q.loc[tr, "dy"].to_numpy(), rcond=None)[0]
            pred[k][te] = np.c_[np.ones(te.sum()), Q.loc[te, cols].to_numpy()] @ beta
    res = []
    se = {k: (Q.dy.to_numpy() - pred[k]) ** 2 for k in sets}
    perp = pd.DataFrame({k: pd.Series(v).groupby(Q.subject.to_numpy()).mean() for k, v in se.items()})
    for k in sets:
        r = [np.corrcoef(pred[k][g.index], g.dy)[0, 1] for _, g in Q.groupby("subject") if len(g) >= 8 and np.std(pred[k][g.index]) > 0]
        res.append(dict(model=k, rmse=float(np.sqrt(se[k].mean())), skill_vs_zero=float(1 - se[k].mean() / se["zero_change"].mean()),
                        within_corr_median=float(np.median(r)) if r else np.nan, n_part_corr=len(r)))
    comp = {}
    for a, b in (("HR+phase", "PAT+HR+phase"), ("HR", "PAT+HR"), ("zero_change", "PAT")):
        m, lo, hi = M.boot_mean((perp[a] - perp[b]).to_numpy(), n_boot, seed)
        comp[f"{a}_minus_{b}_mse"] = dict(mean=m, lo=lo, hi=hi)
    return pd.DataFrame(res), comp, dict(n_win=len(Q), n_part=int(Q.subject.nunique()))


# ---------------- influence ----------------
def influence(d, x, y="sbp"):
    q = M.prep(d, x, y); S = M.suff(q)
    full = M.fe_slope(S)
    loo = pd.Series({i: M.fe_slope(S.drop(i)) for i in S.index})
    top = (loo - full).abs().sort_values(ascending=False).index[:5]
    return dict(full=float(full), loo_min=float(loo.min()), loo_max=float(loo.max()),
                drop_top5=float(M.fe_slope(S.drop(top))), top5=[int(i) for i in top], n_part=len(S))


# ---------------- sensitivity ----------------
def sensitivity(B_raw, bp, seg, site="ear", y="sbp"):
    rows = []
    def run(name, cfg_over=None, jitter=None, lag=0.0, est="B"):
        cfg = {**W.CFG, **(cfg_over or {})}
        Bf = W.flag_valid(B_raw, cfg, jitter=jitter)
        Wd = W.select(W.build_windows(Bf, bp, seg, cfg, bp_lag_s=lag), site, cfg)
        r = M.fit(Wd, f"{est}_{site}", y, n_boot=500)
        r.update(analysis=name); rows.append(r)
    run("primary")
    for t in (0.70, 0.90):
        run(f"template_r_{t}", dict(tc_thr=t))
    for dev in (30.0, 100.0):
        run(f"pat_dev_{int(dev)}ms", dict(pat_dev=dev))
    if "foot_ear" in B_raw:                                       # intersecting-tangent foot instead of max upslope
        Bt = B_raw.copy(); Bt["pat_ear"] = Bt.foot_ear; Bt["pat_fin"] = Bt.foot_fin
        Bf = W.flag_valid(Bt); Wd = W.select(W.build_windows(Bf, bp, seg), site)
        r = M.fit(Wd, f"B_{site}", y, n_boot=500); r.update(analysis="foot_based_PAT"); rows.append(r)
    run("window_15s", dict(win_s=15.0, min_valid=10, min_bp_updates=8))
    run("window_60s", dict(win_s=60.0, min_valid=40, min_bp_updates=30))
    for lag in (-5.0, 5.0):
        run(f"bp_lag_{int(lag)}s", lag=lag)
    for sd in (10.0, 30.0):
        run(f"sync_jitter_{int(sd)}ms", jitter=(sd, sd))
    return pd.DataFrame(rows)


# ---------------- timing precision and matched-coverage abstention ----------------
def split_half(d, site):
    """timing precision of the window estimate: SD of (odd - even valid-beat medians)/sqrt(2) in ms, and window-level ICC(1)-style reliability."""
    q = d[[f"h1_{site}", f"h2_{site}", "subject"]].dropna()
    if len(q) < 30:
        return {}
    e = (q[f"h1_{site}"] - q[f"h2_{site}"]) / np.sqrt(2)
    tot = np.var(((q[f"h1_{site}"] + q[f"h2_{site}"]) / 2), ddof=1)
    return dict(n_win=len(q), precision_sd_ms=float(e.std(ddof=1)), reliability=float(max(0.0, 1 - (e.var(ddof=1) / 2) / tot)))


def _t(d, x, y):
    S = M.suff(M.prep(d, x, y))
    b = M.fe_slope(S); n = S.n.sum() - len(S)
    rss = S.syy.sum() - b * S.sxy.sum()
    return b, b / np.sqrt(rss / max(n - 1, 1) / S.sxx.sum())


def matched_coverage(d, site, y="sbp", covs=(1.0, 0.75, 0.5), n_rand=200, seed=0):
    """quality abstention (keep windows with the highest valid-beat fraction) vs random window removal at the same coverage.
    Reports the within-person slope and its t on the retained windows. Random removal is the null for 'improves because less data'."""
    x = f"B_{site}"; q = d.dropna(subset=[x, y]).copy(); rng = np.random.default_rng(seed); rows = []
    for c in covs:
        k = int(round(c * len(q)))
        keep = q.sort_values(f"frac_valid_{site}", ascending=False, kind="stable").head(k)
        b, t = _t(keep, x, y)
        rb, rt = [], []
        for _ in range(n_rand if c < 1 else 1):
            sub = q.iloc[rng.choice(len(q), k, replace=False)]
            bb, tt = _t(sub, x, y); rb.append(bb); rt.append(tt)
        rows.append(dict(site=site, coverage=c, n_win=k, n_part=int(keep.subject.nunique()), slope_quality=float(b), t_quality=float(t),
                         slope_random_mean=float(np.mean(rb)), t_random_mean=float(np.mean(rt)),
                         t_random_lo=float(np.percentile(rt, 2.5)), t_random_hi=float(np.percentile(rt, 97.5)),
                         t_quality_above_random_95=bool(abs(t) > np.percentile(np.abs(rt), 95)) if c < 1 else False))
    return pd.DataFrame(rows)
