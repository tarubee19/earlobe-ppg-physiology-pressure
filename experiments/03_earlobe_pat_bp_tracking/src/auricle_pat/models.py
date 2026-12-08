"""Within- vs between-person association models and participant-level resampling (protocol v1.0)."""
import warnings
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.multitest import multipletests

UNIT = 10.0   # ms: slopes are reported as mmHg per 10 ms of PAT


def prep(d, x, y, subj="subject"):
    d = d[[subj, x, y]].dropna().copy()
    d["x"] = d[x] / UNIT; d["y"] = d[y]
    d["xb"] = d.groupby(subj).x.transform("mean"); d["xw"] = d.x - d.xb
    d["yw"] = d.y - d.groupby(subj).y.transform("mean")
    return d.rename(columns={subj: "pid"})


def suff(d):
    """per-participant sufficient statistics of the within-person (fixed-effects) slope."""
    g = d.groupby("pid")
    return pd.DataFrame(dict(sxy=g.apply(lambda q: (q.xw * q.yw).sum()), sxx=g.apply(lambda q: (q.xw ** 2).sum()),
                             syy=g.apply(lambda q: (q.yw ** 2).sum()), n=g.size()))


def fe_slope(S):
    return S.sxy.sum() / S.sxx.sum()


def boot_fe(S, n_boot=2000, seed=0):
    rng = np.random.default_rng(seed)
    a = S.sxy.to_numpy(); b = S.sxx.to_numpy(); k = len(S)
    idx = rng.integers(0, k, (n_boot, k))
    return a[idx].sum(1) / b[idx].sum(1)


def fit(d, x, y, n_boot=2000, seed=0):
    """Mixed model BP ~ PAT_within + PAT_between + (1 + PAT_within | participant); falls back to a random intercept."""
    q = prep(d, x, y)
    out = dict(x=x, y=y, n_win=len(q), n_part=q.pid.nunique())
    if q.pid.nunique() < 5 or len(q) < 30:
        return out
    S = suff(q)
    bs = boot_fe(S, n_boot, seed)
    out.update(fe_slope=fe_slope(S), fe_lo=float(np.percentile(bs, 2.5)), fe_hi=float(np.percentile(bs, 97.5)))
    re = "slope"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        m = None
        for spec in ("slope", "intercept"):
            try:
                m = (smf.mixedlm("y ~ xw + xb", q, groups=q.pid, re_formula="~xw") if spec == "slope"
                     else smf.mixedlm("y ~ xw + xb", q, groups=q.pid)).fit(method="lbfgs", reml=True)
                if np.isfinite(m.bse["xw"]) and (spec == "intercept" or m.converged):
                    re = spec; break
            except Exception:
                m = None
        if m is None:                                         # degenerate data (e.g. one window per participant): FE estimate only
            out["re"] = "none"
            return out
    out.update(re=re, within=float(m.params["xw"]), within_se=float(m.bse["xw"]), within_p=float(m.pvalues["xw"]),
               within_lo=float(m.conf_int().loc["xw", 0]), within_hi=float(m.conf_int().loc["xw", 1]),
               between=float(m.params["xb"]), between_se=float(m.bse["xb"]), between_p=float(m.pvalues["xb"]))
    # per-participant within-person Spearman
    rs = [stats.spearmanr(g.xw, g.yw)[0] for _, g in q.groupby("pid") if len(g) >= 8 and g.xw.std() > 0]
    out.update(n_part_corr=len(rs), rho_median=float(np.median(rs)) if rs else np.nan,
               frac_rho_neg=float(np.mean(np.array(rs) < 0)) if rs else np.nan)
    return out


def holm(p, alpha=0.05):
    p = np.asarray(p, float)
    ok = np.isfinite(p)
    r = np.full(len(p), np.nan)
    if ok.any():
        r[ok] = multipletests(p[ok], alpha=alpha, method="holm")[1]
    return r


def boot_diff(d, x1, x2, y, n_boot=2000, seed=0):
    """participant bootstrap of fe_slope(x1) - fe_slope(x2) and |t|-free comparison on identical windows."""
    q = d[["subject", x1, x2, y]].dropna()
    S1 = suff(prep(q, x1, y)); S2 = suff(prep(q, x2, y))
    S1, S2 = S1.align(S2, join="inner", axis=0)
    rng = np.random.default_rng(seed); k = len(S1)
    idx = rng.integers(0, k, (n_boot, k))
    s = lambda S: S.sxy.to_numpy()[idx].sum(1) / S.sxx.to_numpy()[idx].sum(1)
    diff = s(S1) - s(S2)
    return dict(d=float(fe_slope(S1) - fe_slope(S2)), lo=float(np.percentile(diff, 2.5)), hi=float(np.percentile(diff, 97.5)), n_part=k)


def boot_mean(v, n_boot=2000, seed=0):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    rng = np.random.default_rng(seed)
    m = v[rng.integers(0, len(v), (n_boot, len(v)))].mean(1)
    return float(v.mean()), float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))
