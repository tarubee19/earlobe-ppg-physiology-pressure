import numpy as np, pandas as pd


def make(n_part=14, beta=-3.0, bad_frac=0.2, seed=0, dur_s=1500):
    """synthetic beat/bp/segment tables. true within-person slope: BP = base_i + beta * (PAT - pat0_i)/10 ms (+ noise)."""
    rng = np.random.default_rng(seed)
    Bs, Ps, Ss = [], [], []
    for i in range(n_part):
        rec = f"NCC_{i + 1}_1"
        pat0 = rng.normal(280, 25); base = 105 + 0.5 * (pat0 - 280) / 10 + rng.normal(0, 4)
        t = np.cumsum(rng.normal(0.8, 0.03, int(dur_s / 0.8))); t = t[t < dur_s]
        act = np.zeros(len(t), int); act[(t >= 600) & (t < 780)] = 4; act[(t >= 1000) & (t < 1060)] = 3
        # latent slowly varying state per 10 s plus activity effects
        u = np.interp(t, np.arange(0, dur_s + 10, 10), np.cumsum(rng.normal(0, 0.8, int(dur_s / 10) + 1)))
        u = u - u.mean() + 4 * (act == 4) + 8 * (act == 3)
        if beta:
            pat_true = pat0 + (u / beta) * 10 * 0.8                       # PAT shifts follow the latent state
        else:
            pat_true = pat0 + np.interp(t, np.arange(0, dur_s + 10, 10), np.cumsum(rng.normal(0, 0.8, int(dur_s / 10) + 1))) * 3
        bp = base + (beta * (pat_true - pat0) / 10 if beta else 0) + rng.normal(0, 2, len(t)) + (0 if beta else 3 * u)
        hr = 75 + 0.3 * u + rng.normal(0, 4, len(t))
        n = len(t)
        bad = rng.random(n) < bad_frac
        def site(off, sd_noise):
            p = pat_true + off + rng.normal(0, 4, n)
            p = np.where(bad, p + rng.normal(0, 60, n), p)
            tc = np.where(bad, rng.uniform(0.2, 0.8, n), rng.uniform(0.9, 1.0, n))
            return p, tc, np.where(bad, rng.uniform(0.2, 3, n), 1.0)
        pe, tce, are = site(0, 4); pf, tcf, arf = site(-60, 4)
        B = pd.DataFrame(dict(record=rec, t_r=t, rr_ms=60000 / hr, rr_dev=1.0, ecg_ar=1.0, act=act, pat_ear=pe, tc_ear=tce, ar_ear=are,
                              pat_fin=pf, tc_fin=tcf, ar_fin=arf))
        Bs.append(B)
        ut = np.arange(1, dur_s, 0.8)
        bu = np.interp(ut, t, bp)
        Ps.append(pd.DataFrame(dict(record=rec, t=ut, sbp=bu + rng.normal(0, 0.5, len(ut)), dbp=bu * 0.6, cal=1)))
        Ss.append(pd.DataFrame(dict(record=rec, code=[0, 4, 0, 3, 0], start_s=[0, 600, 780, 1000, 1060], end_s=[600, 780, 1000, 1060, dur_s])))
    return pd.concat(Bs, ignore_index=True), pd.concat(Ps, ignore_index=True), pd.concat(Ss, ignore_index=True)
