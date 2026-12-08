"""Three-level random-effects meta-analysis (sessions within participants) by REML, used in Study 3.

Model: b_is = mu + u_i + v_is + e_is,  u ~ N(0, tau_p^2), v ~ N(0, tau_s^2), e ~ N(0, se_is^2) (known).
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import minimize


def _prep(y, se, g):
    _, inv = np.unique(g, return_inverse=True)
    return y, se ** 2, inv, inv.max() + 1


def _stats(y, v, inv, K, tp2, ts2):
    """Closed-form pieces for V_i = diag(v + ts2) + tp2 J (Sherman-Morrison), vectorised over clusters."""
    d = v + ts2
    a = np.bincount(inv, 1 / d, K)            # 1'D^-1 1
    b_y = np.bincount(inv, y / d, K)          # 1'D^-1 y
    c = 1 + tp2 * a
    s1 = np.sum(a - tp2 * a * a / c)          # sum 1'V^-1 1
    s2 = np.sum(b_y - tp2 * a * b_y / c)      # sum 1'V^-1 y
    logdet = np.sum(np.log(d)) + np.sum(np.log(c))
    return d, a, c, s1, s2, logdet


def neg_reml(theta, y, v, inv, K):
    tp2, ts2 = np.exp(theta)
    d, a, c, s1, s2, logdet = _stats(y, v, inv, K, tp2, ts2)
    mu = s2 / s1
    r = y - mu
    q = np.sum(r * r / d) - tp2 * np.sum(np.bincount(inv, r / d, K) ** 2 / c)
    return 0.5 * (logdet + np.log(s1) + q)


def fit(y, se, g, two_level=False):
    """REML fit. Returns dict with mu, se_mu, tau_p, tau_s, I2 shares, PI, BLUP-based person signs."""
    y, se, g = np.asarray(y, float), np.asarray(se, float), np.asarray(g)
    if two_level:
        g = np.arange(len(y))  # every session its own cluster -> tau_p absorbs everything
    yy, v, inv, K = _prep(y, se, g)
    vy = max(np.var(y), 1e-12)
    best = None
    for start in ((0.5, 0.5), (0.1, 0.9), (0.9, 0.1), (0.01, 0.01)):
        th0 = np.log([max(vy * start[0], 1e-10), max(vy * start[1], 1e-10)])
        r = minimize(neg_reml, th0, args=(yy, v, inv, K), method="Nelder-Mead",
                     options=dict(xatol=1e-6, fatol=1e-10, maxiter=4000))
        if best is None or r.fun < best.fun:
            best = r
    tp2, ts2 = np.exp(best.x)
    if two_level:
        ts2, tp2 = tp2, 0.0
        inv = np.arange(len(y)); K = len(y)
    d, a, c, s1, s2, _ = _stats(yy, v, inv, K, tp2, ts2)
    mu = s2 / s1
    se_mu = np.sqrt(1 / s1)
    blup = mu + tp2 * (np.bincount(inv, (yy - mu) / d, K) - tp2 * a * np.bincount(inv, (yy - mu) / d, K) / c)
    w = 1 / se ** 2
    k = len(y)
    v_typ = (k - 1) * w.sum() / (w.sum() ** 2 - (w ** 2).sum())
    tot = tp2 + ts2 + v_typ
    return dict(mu=mu, se_mu=se_mu, z=mu / se_mu, tau_p=np.sqrt(tp2), tau_s=np.sqrt(ts2), v_typ=v_typ,
                I2_person=tp2 / tot, I2_session=ts2 / tot, I2_total=(tp2 + ts2) / tot,
                pi_lo=mu - 1.96 * np.sqrt(tot), pi_hi=mu + 1.96 * np.sqrt(tot),
                pi_true_lo=mu - 1.96 * np.sqrt(se_mu ** 2 + tp2 + ts2), pi_true_hi=mu + 1.96 * np.sqrt(se_mu ** 2 + tp2 + ts2),
                n_sessions=k, n_persons=len(np.unique(g)) if not two_level else None,
                frac_persons_blup_neg=float(np.mean(blup < 0)) if not two_level else None, converged=bool(best.success))
