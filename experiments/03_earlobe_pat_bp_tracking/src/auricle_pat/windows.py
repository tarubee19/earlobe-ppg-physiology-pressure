"""Beat table -> 30-s analysis windows with four window-level timing estimators (protocol v1.0, Phase 2/3)."""
import glob, os
import numpy as np, pandas as pd

ACT = {0: "rest", 1: "breath_hold", 2: "valsalva", 3: "exercise", 4: "cold_pressor", 9: "unlabelled"}
SITES = ("ear", "fin", "diff")
CFG = dict(tc_thr=0.85, ar_lo=0.4, ar_hi=2.5, rr_lo=0.8, rr_hi=1.25, ecg_lo=0.5, ecg_hi=2.0, pat_dev=60.0,
           win_s=30.0, min_valid=20, min_valid_frac=0.5, min_bp_updates=15, min_cal_frac=0.8)


def load(root):
    rd = lambda sub, pat: pd.concat([pd.read_csv(f) for f in sorted(glob.glob(f"{root}/{sub}/{pat}"))], ignore_index=True)
    return rd("beats", "*.csv.gz"), rd("bp", "*.csv.gz"), rd("segments", "*.csv")


def flag_valid(B, cfg=CFG, jitter=None, seed=0):
    """adds per-site validity, PAT-difference columns and a quality weight. `jitter` = (sd_ms, offset_ms) simulates sync error."""
    B = B.copy()
    rng = np.random.default_rng(seed)
    if jitter:
        sd, off = jitter
        for s in ("ear", "fin"):
            B[f"pat_{s}"] += rng.normal(0, sd, len(B))
        if off:
            o = {r: rng.uniform(-off, off) for r in B.record.unique()}
            B["pat_ear"] += B.record.map(o)
    B["ok_ctx"] = (B.rr_dev.between(cfg["rr_lo"], cfg["rr_hi"]) & B.ecg_ar.between(cfg["ecg_lo"], cfg["ecg_hi"]))
    for s in ("ear", "fin"):
        med = B.groupby("record")[f"pat_{s}"].transform(lambda x: x.rolling(31, center=True, min_periods=5).median())
        dev_ok = (B[f"pat_{s}"] - med).abs() <= cfg["pat_dev"]
        B[f"valid_{s}"] = (B[f"tc_{s}"] >= cfg["tc_thr"]) & B[f"ar_{s}"].between(cfg["ar_lo"], cfg["ar_hi"]) & B.ok_ctx & dev_ok & B[f"pat_{s}"].notna()
        B[f"w_{s}"] = np.where(B[f"pat_{s}"].notna() & B.ok_ctx, ((B[f"tc_{s}"] - 0.5) / 0.5).clip(0, 1), 0.0)
        B[f"fin_{s}"] = B[f"pat_{s}"].notna()
    B["pat_diff"] = B.pat_ear - B.pat_fin
    B["valid_diff"] = B.valid_ear & B.valid_fin
    B["w_diff"] = np.minimum(B.w_ear, B.w_fin)
    B["fin_diff"] = B.pat_diff.notna()
    return B


def wmedian(x, w):
    o = np.argsort(x); x, w = x[o], w[o]
    c = np.cumsum(w)
    return x[np.searchsorted(c, 0.5 * c[-1])] if c[-1] > 0 else np.nan


def mad(x):
    return float(np.median(np.abs(x - np.median(x)))) if len(x) else np.nan


def build_windows(B, bp, seg, cfg=CFG, bp_lag_s=0.0):
    """B must come from flag_valid. One row per participant-record window."""
    W = cfg["win_s"]
    rows = []
    cpt = seg[seg.code == 4]
    for rec, g in B.groupby("record"):
        sub = int(rec.split("_")[1])
        b = bp[(bp.record == rec) & (bp.cal == 1)]
        ball = bp[bp.record == rec]
        cp = cpt[cpt.record == rec]
        gw = g.assign(win=(g.t_r // W).astype(int))
        for k, h in gw.groupby("win"):
            a0, a1 = k * W, (k + 1) * W
            codes = h.act.value_counts()
            if codes.iloc[0] / len(h) < 0.8:
                continue
            code = int(codes.index[0]); phase = ACT.get(code, "other")
            for _, c in cp.iterrows():
                if code in (0, 9) and c.start_s - 60 <= a0 and a1 <= c.start_s:
                    phase = "cpt_baseline"
                elif code == 4 and c.start_s <= a0 and a1 <= c.end_s:
                    phase = "cpt_stimulus"
                elif code in (0, 9) and c.end_s <= a0 and a1 <= c.end_s + 60:
                    phase = "cpt_recovery"
            m = b[(b.t >= a0 + bp_lag_s) & (b.t < a1 + bp_lag_s)]
            n_all = ((ball.t >= a0 + bp_lag_s) & (ball.t < a1 + bp_lag_s)).sum()
            if len(m) < cfg["min_bp_updates"] or len(m) / max(n_all, 1) < cfg["min_cal_frac"]:
                continue
            row = dict(record=rec, subject=sub, win=k, t0=a0, activity=code, phase=phase, n_beats=len(h),
                       hr=float(np.median(60000 / h.rr_ms)), sbp=float(m.sbp.median()), dbp=float(m.dbp.median()))
            for s in SITES:
                x = h[f"pat_{s}"].to_numpy(); v = h[f"valid_{s}"].to_numpy(); w = h[f"w_{s}"].to_numpy()
                fin = h[f"fin_{s}"].to_numpy()
                nv = int(v.sum())
                row[f"n_det_{s}"] = int(fin.sum()); row[f"n_valid_{s}"] = nv
                row[f"frac_valid_{s}"] = nv / max(fin.sum(), 1)
                row[f"A_{s}"] = float(np.median(x[fin])) if fin.sum() >= 5 else np.nan
                row[f"mad_A_{s}"] = mad(x[fin]) if fin.sum() >= 5 else np.nan
                if nv >= 1:
                    row[f"B_{s}"] = float(np.median(x[v])); row[f"mad_B_{s}"] = mad(x[v])
                    if nv >= 6:                                    # split-half (odd/even valid beats) for timing precision
                        row[f"h1_{s}"] = float(np.median(x[v][::2])); row[f"h2_{s}"] = float(np.median(x[v][1::2]))
                ww = np.where(fin, w, 0.0)
                if ww.sum() >= 1:
                    wm = wmedian(x[fin], ww[fin]); row[f"C_{s}"] = float(wm)
                    row[f"mad_C_{s}"] = float(wmedian(np.abs(x[fin] - wm), ww[fin]))
            rows.append(row)
    return pd.DataFrame(rows)


def select(Wd, site, cfg=CFG):
    """windows usable at a site: >= min_valid valid beats. D flag = also valid fraction >= min_valid_frac."""
    d = Wd[Wd[f"n_valid_{site}"] >= cfg["min_valid"]].copy()
    d["D_ok"] = d[f"frac_valid_{site}"] >= cfg["min_valid_frac"]
    return d
