"""Participant-level statistics shared by Studies 1 and 2 (protocol v1.0, general rules)."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats


def hodges_lehmann(x):
    x = np.asarray(x, float)
    w = (x[:, None] + x[None, :]) / 2
    return float(np.median(w[np.triu_indices(len(x))]))


def rank_biserial(x):
    x = np.asarray(x, float)
    x = x[x != 0]
    r = stats.rankdata(np.abs(x))
    tp, tn = r[x > 0].sum(), r[x < 0].sum()
    return float((tp - tn) / (tp + tn)) if (tp + tn) > 0 else 0.0


def boot_mean_ci(x, n=10000, seed=0):
    x = np.asarray(x, float)
    rng = np.random.default_rng(seed)
    b = x[rng.integers(0, len(x), (n, len(x)))].mean(1)
    return float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))


def one_sample(x, n_boot=10000, seed=0, alternative="two-sided"):
    x = np.asarray(pd.Series(x).dropna(), float)
    if len(x) < 5:
        return dict(n=len(x))
    lo, hi = boot_mean_ci(x, n_boot, seed)
    p = float(stats.wilcoxon(x, alternative=alternative).pvalue) if np.any(x != 0) else 1.0
    return dict(n=int(len(x)), mean=float(x.mean()), median=float(np.median(x)), hl=hodges_lehmann(x),
                ci_lo=lo, ci_hi=hi, p=p, r_rb=rank_biserial(x), n_pos=int((x > 0).sum()), n_neg=int((x < 0).sum()))


def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    adj = np.empty_like(p)
    run = 0.0
    for r, i in enumerate(o):
        run = max(run, min(1.0, (len(p) - r) * p[i]))
        adj[i] = run
    return adj


def rmcorr(df, x, y, subject):
    """Repeated-measures correlation (Bakdash & Marusich 2017): within-subject centred Pearson r, df = N - k - 1."""
    d = df[[subject, x, y]].dropna()
    d = d[d.groupby(subject)[x].transform("size") >= 2]
    xc = d[x] - d.groupby(subject)[x].transform("mean")
    yc = d[y] - d.groupby(subject)[y].transform("mean")
    r = float(np.sum(xc * yc) / np.sqrt(np.sum(xc ** 2) * np.sum(yc ** 2)))
    k = d[subject].nunique()
    dof = len(d) - k - 1
    t = r * np.sqrt(dof / max(1 - r ** 2, 1e-12))
    return dict(r=r, n_obs=int(len(d)), n_subj=int(k), p=float(2 * stats.t.sf(abs(t), dof)))
