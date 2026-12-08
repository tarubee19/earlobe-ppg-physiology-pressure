# Vendored from earcuff_project/src/earppg/features.py (commit f771178), unchanged.
"""Beat-level morphology features (reused from the verified pilot, pa_ppg/features.py, and extended with systolic-peak
characteristics for the follow-up study).

Beats come from the authors' index files (foot-to-foot, paired). Time base = sample index / FS (see decision D2).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import signal, stats

FS = 100.0
N_TEMPLATE = 100
PRIMARY = ["amp", "pi", "rise_ms", "width50_ms", "area_norm", "wf_corr"]


def resample_beat(x: np.ndarray, n: int = N_TEMPLATE) -> np.ndarray:
    """Linear-interpolate a beat to n points (no FFT ringing)."""
    x = np.asarray(x, float)
    return np.interp(np.linspace(0, len(x) - 1, n), np.arange(len(x)), x)


def unit_beat(x: np.ndarray) -> np.ndarray:
    """Remove the foot line (linear detrend between first and last sample) and scale to [0, 1]."""
    x = np.asarray(x, float)
    base = np.linspace(x[0], x[-1], len(x))
    y = x - base
    lo, hi = y.min(), y.max()
    return (y - lo) / (hi - lo) if hi > lo else np.zeros_like(y)


def beat_features(x: np.ndarray, fs: float = FS) -> dict:
    """Morphology features of one foot-to-foot beat (AC signal, positive pulse)."""
    x = np.asarray(x, float)
    n = len(x)
    out = {"dur_ms": 1000 * (n - 1) / fs}
    if n < 5 or not np.all(np.isfinite(x)):
        return out
    base = np.linspace(x[0], x[-1], n)
    y = x - base
    ip = int(np.argmax(y))
    amp = float(y[ip])
    out["amp"] = amp
    if amp <= 0:
        return out
    out["rise_ms"] = 1000 * ip / fs
    out["fall_ms"] = 1000 * (n - 1 - ip) / fs
    # width at 50 % amplitude with linear interpolation of the crossings
    half = 0.5 * amp
    above = np.where(y >= half)[0]
    if len(above):
        i0, i1 = above[0], above[-1]
        l = i0 - (y[i0] - half) / (y[i0] - y[i0 - 1]) if i0 > 0 and y[i0] != y[i0 - 1] else float(i0)
        r = i1 + (y[i1] - half) / (y[i1] - y[i1 + 1]) if i1 < n - 1 and y[i1] != y[i1 + 1] else float(i1)
        out["width50_ms"] = 1000 * (r - l) / fs
    out["area"] = float(np.trapezoid(y) / fs) if hasattr(np, "trapezoid") else float(np.trapz(y) / fs)
    out["area_norm"] = out["area"] / (amp * (n - 1) / fs)
    d1 = np.gradient(y) * fs
    out["upslope_norm"] = float(d1[: max(ip, 1) + 1].max() / amp)
    yn = y / amp
    out["skew"] = float(stats.skew(yn))
    out["peak_frac"] = ip / (n - 1)                                  # systolic peak position within the beat
    above90 = np.where(yn >= 0.9)[0]
    out["width90_ms"] = 1000 * (above90[-1] - above90[0]) / fs       # systolic peak sharpness
    # local maxima of the unit beat (prominence >= 5 % of amplitude): 1 = single peak, >= 2 = systolic + diastolic wave
    pk, pr = signal.find_peaks(yn, prominence=0.05)
    out["n_peaks"] = int(len(pk))
    others = [yn[i] for i in pk if i != ip]
    out["second_peak_rel"] = float(max(others)) if others else 0.0   # 0 when no secondary wave is visible
    d2 = np.gradient(d1) / fs
    out["d2_min_norm"] = float(d2.min() / amp)                        # second-derivative depth (shape)
    return out


def template_corr(a: np.ndarray, b: np.ndarray) -> float:
    ua, ub = resample_beat(unit_beat(a)), resample_beat(unit_beat(b))
    if ua.std() == 0 or ub.std() == 0:
        return np.nan
    return float(np.corrcoef(ua, ub)[0, 1])


def session_beats(D: pd.DataFrame, I: pd.DataFrame, subject: str, session: int, keep_templates=False):
    """Feature table for every indexed beat pair in one session."""
    w = D["PPG_Wrist_G_AC"].to_numpy(float)
    f = D["PPG_Finger_G_AC"].to_numpy(float)
    raw = D["PPG_Wrist_G"].to_numpy(float)
    pres = D["Pressure"].to_numpy(float)
    n = len(D)
    rows, tw, tf = [], [], []
    for k, r in enumerate(I.itertuples(index=False)):
        ws, we, fs_, fe = int(r.wrist_s), int(r.wrist_e), int(r.finger_s), int(r.finger_e)
        if not (0 <= ws < we <= n and 0 <= fs_ < fe <= n):
            continue
        wb, fb = w[ws:we + 1], f[fs_:fe + 1]
        fw, ff = beat_features(wb), beat_features(fb)
        row = {"subject": subject, "session": session, "beat": k, "wrist_s": ws, "wrist_e": we, "finger_s": fs_, "finger_e": fe,
               "t_s": ws / FS, "wrist_t": str(r.wrist_t), "finger_t": str(r.finger_t),
               "pressure": float(np.mean(pres[ws:we + 1])), "pressure_sd": float(np.std(pres[ws:we + 1])),
               "dc": float(np.mean(raw[ws:we + 1]))}
        for kk, v in fw.items():
            row[f"w_{kk}"] = v
        for kk, v in ff.items():
            row[f"f_{kk}"] = v
        if "amp" in fw and row["dc"] != 0:
            row["w_pi"] = 100 * fw["amp"] / abs(row["dc"])
        row["wf_corr"] = template_corr(wb, fb) if fw.get("amp", 0) > 0 and ff.get("amp", 0) > 0 else np.nan
        row["wf_lag_ms"] = 1000 * (ws - fs_) / FS
        rows.append(row)
        if keep_templates:
            tw.append(resample_beat(unit_beat(wb)))
            tf.append(resample_beat(unit_beat(fb)))
    B = pd.DataFrame(rows)
    if keep_templates:
        return B, np.array(tw, np.float32), np.array(tf, np.float32)
    return B


def quality_mask(B: pd.DataFrame, side: str = "w") -> pd.Series:
    """Morphology-independent validity (pre-registered)."""
    d = B[f"{side}_dur_ms"]
    return (d >= 330) & (d <= 1500) & (B[f"{side}_amp"] > 0) & np.isfinite(B["pressure"])
