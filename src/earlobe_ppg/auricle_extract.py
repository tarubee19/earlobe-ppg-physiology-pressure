"""Study 1 extraction: ear vs finger PPG window features around Auricle activity episodes (protocol v1.0, Study 1).

Per record and episode, it builds baseline/stimulus windows from Activity_Annotations only. For each window and site
(ear, finger) it computes beat-median morphology with three template-correlation thresholds, plus CNAP window BP.
Sham windows come from long rest segments. Checkpointed per record (one CSV each).

    python -m earlobe_ppg.auricle_extract --root /content/auricle --out <drive>/portfolio/study1
"""
from __future__ import annotations

import argparse
import glob
import os
import time

import numpy as np
import pandas as pd
from scipy.signal import butter, find_peaks, sosfiltfilt

from .earppg_features import beat_features, resample_beat, unit_beat

FS = 1000
EXCLUDED_NCC = {5, 23}  # no pulsatile ear PPG (prior Phase 0)
THRESHOLDS = {"t85": 0.85, "t90": 0.90, "tnone": None}
MIN_VALID = 10
NAMES = {1: "breath_hold", 2: "valsalva", 3: "exercise", 4: "cold_pressor"}


def bp_filter(x, lo, hi, fs):
    return sosfiltfilt(butter(3, [lo, hi], btype="band", fs=fs, output="sos"), x)


def lp_filter(x, hi, fs):
    return sosfiltfilt(butter(2, hi, btype="low", fs=fs, output="sos"), x)


def runs(x):
    ch = np.flatnonzero(np.diff(x)) + 1
    st = np.r_[0, ch]
    en = np.r_[ch, len(x)]
    return list(zip(x[st], st, en))


def polarity(x100):
    d = np.diff(x100)
    return 1.0 if pd.Series(d).skew() >= 0 else -1.0


def site_window(x100, dc100, a, b):
    """Beat-median features on [a, b) in 100-Hz samples, for each template threshold."""
    out = {}
    seg = x100[a:b]
    if len(seg) < 300 or not np.isfinite(seg).all():
        return out
    rng = np.percentile(seg, 95) - np.percentile(seg, 5)
    out["amp_p95p5"] = float(rng)
    out["dc"] = float(np.mean(dc100[a:b]))
    if rng <= 0:
        return out
    feet, _ = find_peaks(-seg, distance=33, prominence=0.25 * rng)
    rows, T = [], []
    for i in range(len(feet) - 1):
        bt = seg[feet[i]:feet[i + 1] + 1]
        f = beat_features(bt, fs=100.0)
        rows.append(f)
        T.append(resample_beat(unit_beat(bt)))
    if not rows:
        return out
    B = pd.DataFrame(rows)
    base = B.dur_ms.between(330, 1500) & (B.get("amp", pd.Series(0.0, index=B.index)) > 0)
    out["n_beats"] = int(len(B))
    if base.sum() < 3:
        return out
    T = np.asarray(T)
    t0 = np.median(T[base.to_numpy()], axis=0)
    r = np.array([np.corrcoef(t, t0)[0, 1] if t.std() > 0 else np.nan for t in T])
    out["tmpl_corr_median"] = float(np.nanmedian(r[base.to_numpy()]))
    for tag, thr in THRESHOLDS.items():
        v = base if thr is None else base & (r >= thr)
        out[f"n_valid_{tag}"] = int(v.sum())
        if v.sum() < MIN_VALID:
            continue
        V = B[v]
        for c in ("amp", "rise_ms", "width50_ms", "area_norm", "peak_frac", "dur_ms"):
            if c in V:
                out[f"{c}_{tag}"] = float(V[c].median())
    return out


def bp_window(M, cal, a, b):
    a, b = max(0, a), min(len(M), b)
    if b - a < FS:
        return dict(map_cov=0.0, map_n=0, map=np.nan, map_ok=False)
    m = cal[a:b] == 1
    s = M[a:b]
    ch = np.flatnonzero((np.diff(s) != 0) & np.isfinite(s[1:])) + 1
    ch = ch[m[ch]]
    v = s[ch]
    mp = float(np.median(v)) if len(v) else np.nan
    ok = bool(m.mean() >= 0.8 and len(ch) >= 15 and np.isfinite(mp) and 40 <= mp <= 200)
    return dict(map_cov=float(m.mean()), map_n=int(len(ch)), map=mp, map_ok=ok)


def baseline_window(act, onset):
    """[onset-70 s, onset-10 s] inside codes {0, 9}; else the longest such stretch ending at onset-10 s (>= 30 s)."""
    end = onset - 10 * FS
    if end <= 0:
        return None
    start = max(0, end - 60 * FS)
    ok = np.isin(act[start:end], (0, 9))
    if ok.all():
        return start, end, 60.0
    bad = np.flatnonzero(~ok)
    s2 = start + bad[-1] + 1
    if (end - s2) >= 30 * FS:
        return s2, end, (end - s2) / FS
    return None


def stimulus_windows(code, s, e):
    if code == 4:
        return {"cpt_30_90": (s + 30 * FS, s + 90 * FS), "cpt_0_30": (s, s + 30 * FS),
                "cpt_90_180": (s + 90 * FS, min(e, s + 180 * FS)), "cpt_60_180": (s + 60 * FS, min(e, s + 180 * FS))}
    return {"whole": (s, e)}


def process(path, rec):
    import wfdb
    hdr = wfdb.rdheader(path)
    names = hdr.sig_name
    need = ["Activity_Annotations", "PPG_Ear", "PPG_Finger", "CNAP_Annotations", "Mean_BP"]
    use = [c for c in need if c in names]
    audit = dict(record=rec, fs=hdr.fs, sig_len=hdr.sig_len, channels="|".join(names),
                 has_ear="PPG_Ear" in names, has_finger="PPG_Finger" in names, has_act="Activity_Annotations" in names)
    if not (audit["has_ear"] and audit["has_finger"] and audit["has_act"]):
        audit["status"] = "missing_channel"
        return pd.DataFrame(), audit
    r = wfdb.rdrecord(path, channel_names=use)
    X = {n: r.p_signal[:, i] for i, n in enumerate(r.sig_name)}
    act = np.nan_to_num(X["Activity_Annotations"], nan=9).round().astype(int)
    cal = np.nan_to_num(X.get("CNAP_Annotations", np.zeros(len(act)))).round().astype(int)
    M = X.get("Mean_BP", np.full(len(act), np.nan))
    S = {}
    for site, ch in (("ear", "PPG_Ear"), ("finger", "PPG_Finger")):
        raw = np.nan_to_num(X[ch])
        xb = bp_filter(raw, 0.5, 8, FS)
        x100 = xb[::10]
        pol = polarity(x100)
        S[site] = (pol * x100, lp_filter(raw, 0.3, FS)[::10])
        audit[f"{site}_polarity"] = pol
        audit[f"{site}_raw_mean"] = float(np.mean(raw))
        audit[f"{site}_raw_p5"], audit[f"{site}_raw_p95"] = map(float, np.percentile(raw, [5, 95]))
    segs = runs(act)
    rows = []

    def add(kind, k, code, onset, Bw, Sw_dict, prev_code):
        for wname, (a, b) in Sw_dict.items():
            row = dict(record=rec, kind=kind, episode=k, activity=int(code), activity_name=NAMES.get(int(code), "sham"),
                       window=wname, onset_s=onset / FS, b_start=Bw[0] / FS, b_end=Bw[1] / FS, b_len_s=Bw[2],
                       s_start=a / FS, s_end=b / FS, prev_code=int(prev_code))
            for site in ("ear", "finger"):
                x, dc = S[site]
                for tag, (wa, wb) in (("B", (Bw[0], Bw[1])), ("S", (a, b))):
                    f = site_window(x, dc, wa // 10, wb // 10)
                    row.update({f"{site}_{tag}_{key}": v for key, v in f.items()})
            for tag, (wa, wb) in (("B", (Bw[0], Bw[1])), ("S", (a, b))):
                row.update({f"bp_{tag}_{key}": v for key, v in bp_window(M, cal, wa, wb).items()})
            rows.append(row)

    for k, (code, s, e) in enumerate(segs):
        prev_code = segs[k - 1][0] if k > 0 else -1
        if code in NAMES:
            Bw = baseline_window(act, s)
            if Bw is None:
                rows.append(dict(record=rec, kind="episode", episode=k, activity=int(code), activity_name=NAMES[code],
                                 window="excluded_no_baseline", onset_s=s / FS, prev_code=int(prev_code)))
                continue
            add("episode", k, code, s, Bw, stimulus_windows(code, s, e), prev_code)
        elif code == 0 and (e - s) >= 200 * FS:
            t = s + 100 * FS
            add("sham", k, 0, t, (t - 70 * FS, t - 10 * FS, 60.0), {"sham_30_90": (t + 30 * FS, t + 90 * FS)}, prev_code)
    audit["status"] = "ok"
    audit["n_rows"] = len(rows)
    return pd.DataFrame(rows), audit


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(f"{a.out}/per_record", exist_ok=True)
    heas = sorted(glob.glob(f"{a.root}/data/*/*.hea"))
    log = []
    t0 = time.time()
    for h in heas:
        rec = os.path.basename(h)[:-4]
        parts = rec.split("_")
        ck = f"{a.out}/per_record/{rec}.csv"
        if parts[0] == "NCC" and int(parts[1]) in EXCLUDED_NCC:
            log.append(dict(record=rec, status="excluded_no_ear_pulse"))
            continue
        if os.path.exists(ck) and os.path.exists(f"{a.out}/per_record/{rec}.audit.csv"):
            log.append(pd.read_csv(f"{a.out}/per_record/{rec}.audit.csv").iloc[0].to_dict())
            continue
        try:
            T, info = process(h[:-4], rec)
            T.to_csv(ck, index=False)
            pd.DataFrame([info]).to_csv(f"{a.out}/per_record/{rec}.audit.csv", index=False)
            log.append(info)
        except Exception as ex:  # noqa: BLE001
            import traceback
            print(traceback.format_exc(), flush=True)
            log.append(dict(record=rec, status="error " + repr(ex)[:150]))
        print(rec, log[-1].get("status"), log[-1].get("n_rows"), f"{time.time() - t0:.0f}s", flush=True)
    parts = [pd.read_csv(f) for f in sorted(glob.glob(f"{a.out}/per_record/*.csv"))
             if not f.endswith(".audit.csv") and os.path.getsize(f) > 1]
    pd.concat(parts, ignore_index=True).to_csv(f"{a.out}/study1_windows.csv.gz", index=False, float_format="%.6g")
    pd.DataFrame(log).to_csv(f"{a.out}/study1_audit.csv", index=False)
    print("DONE", len(parts), "records", f"{(time.time() - t0) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    main()
