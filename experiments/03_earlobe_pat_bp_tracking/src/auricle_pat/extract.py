"""Beat-level pulse-arrival timing from the Auricle WFDB records (1 kHz): ECG R-peaks, ear and finger PPG.

Per record, writes (checkpointed, safe to re-run):
  <out>/beats/<record>.csv.gz        one row per ECG beat: timing, per-site quality components, activity code
  <out>/bp/<record>.csv.gz           CNAP beat-to-beat updates (time, SBP, DBP, calibrated flag)
  <out>/segments/<record>.csv        activity-annotation runs
  <out>/extract_log.csv              per-record polarity, beat counts, status

PAT definition (frozen in docs/protocol_v1.md): R-peak to the maximum upslope of the zero-phase 0.5-15 Hz PPG,
searched in [80 ms, min(600 or 700 ms, RR-50 ms)] after the R-peak. Zero-phase filtering adds no delay.
Constant sensor delays (e.g. the ear device's internal processing) are not corrected; they cancel in within-person slopes.
"""
import argparse, os, time
import numpy as np, pandas as pd
from scipy.ndimage import median_filter
from scipy.signal import butter, find_peaks, sosfiltfilt
from scipy.stats import skew

FS = 1000
SEG = (-150, 450)          # ms around the upslope used for the morphology (template) check
SEARCH = {"ear": (80, 600), "fin": (80, 700)}


def bp_filter(x, lo, hi, fs=FS, order=3):
    return sosfiltfilt(butter(order, [lo, hi], btype="band", fs=fs, output="sos"), x)


def detect_r(ecg, fs=FS):
    """R-peak indices from the 5-30 Hz band-passed ECG (polarity chosen so that R is the dominant deflection)."""
    e = bp_filter(np.nan_to_num(ecg), 5, 30, fs)
    if abs(np.percentile(e, 99.9)) < abs(np.percentile(e, 0.1)):
        e = -e
    r, _ = find_peaks(e, distance=int(0.30 * fs), height=0.4 * np.percentile(e, 98))
    return r, e


POLARITY = 1      # fixed device polarity for both BIOPAC PPG channels (decision D11)


def ppg_prep(x, fs=FS, pol=POLARITY):
    """zero-phase 0.5-15 Hz PPG with a fixed polarity; returns (x, d, skew-heuristic polarity kept for the audit only)."""
    x = np.nan_to_num(x - np.nanmean(x))
    y = bp_filter(x, 0.5, 15, fs, order=2)
    d = np.gradient(y) * fs
    heur = 1 if skew(d[::5]) >= 0 else -1
    return pol * y, pol * d, heur


def beat_timing(y, d, r, site, fs=FS):
    """per beat: PAT (ms), upslope, amplitude, morphology segment. NaN where the search window is invalid."""
    n = len(r) - 1
    lo, hi = SEARCH[site]
    pat = np.full(n, np.nan); up = np.full(n, np.nan); amp = np.full(n, np.nan); foot = np.full(n, np.nan)
    a0, a1 = int(SEG[0] * fs / 1000), int(SEG[1] * fs / 1000)
    M = np.full((n, a1 - a0), np.nan)
    for i in range(n):
        rr = r[i + 1] - r[i]
        s = r[i] + int(lo * fs / 1000); t = r[i] + int(min(hi, rr * 1000 / fs - 50) * fs / 1000)
        if t - s < 20 or t >= len(d):
            continue
        k = s + int(np.argmax(d[s:t])); pat[i] = (k - r[i]) * 1000 / fs; up[i] = d[k]
        m0 = max(k - int(0.25 * fs), r[i]); m = m0 + int(np.argmin(y[m0:k + 1]))     # local minimum before the upstroke
        if d[k] > 0:                                                                  # intersecting-tangent foot (sensitivity only)
            foot[i] = (k - (y[k] - y[m]) / d[k] * fs - r[i]) * 1000 / fs
        if k + a1 < len(y) and k + a0 >= 0:
            seg = y[k + a0:k + a1]
            amp[i] = seg[-a0:-a0 + 300].max() - seg[:-a0].min()
            sd = seg.std()
            if sd > 0:
                M[i] = (seg - seg.mean()) / sd
    return pat, up, amp, M, foot


def morphology_quality(M, amp, win=31):
    """correlation of each beat with the rolling median template (win beats) and amplitude relative to the rolling median."""
    n = len(M)
    ok = np.isfinite(M).all(axis=1)
    tc = np.full(n, np.nan); ar = np.full(n, np.nan)
    if ok.sum() < 5:
        return tc, ar
    F = np.where(ok[:, None], M, np.nanmedian(M[ok], axis=0))
    T = median_filter(F, size=(win, 1), mode="nearest")
    num = (F * T).sum(axis=1) - F.shape[1] * F.mean(axis=1) * T.mean(axis=1)
    den = F.shape[1] * F.std(axis=1) * T.std(axis=1)
    tc = np.where(ok & (den > 0), num / np.where(den > 0, den, 1), np.nan)
    a = np.where(ok & np.isfinite(amp), amp, np.nan)
    med = pd.Series(a).rolling(win, center=True, min_periods=5).median().to_numpy()
    ar = a / med
    return tc, ar


def runs(x):
    ch = np.flatnonzero(np.diff(x) != 0) + 1
    st = np.r_[0, ch]; en = np.r_[ch, len(x)]
    return pd.DataFrame(dict(code=x[st], start_s=st / FS, end_s=en / FS))


def bp_updates(S, D, cal):
    ch = np.flatnonzero((np.diff(S) != 0) & np.isfinite(S[1:])) + 1
    return pd.DataFrame(dict(t=ch / FS, sbp=S[ch], dbp=D[ch], cal=(cal[ch] == 1).astype(int)))


def process_arrays(ecg, ear, fin, act, hr_cnap=None):
    r, e = detect_r(ecg)
    if len(r) < 20:
        return None, dict(status="few_r_peaks", n_r=len(r))
    out = {}
    pols = {}
    for site, x in (("ear", ear), ("fin", fin)):
        y, d, pol = ppg_prep(x); pols[site] = pol
        pat, up, amp, M, foot = beat_timing(y, d, r, site)
        tc, ar = morphology_quality(M, amp)
        out[f"pat_{site}"] = pat; out[f"tc_{site}"] = tc; out[f"ar_{site}"] = ar; out[f"up_{site}"] = up; out[f"foot_{site}"] = foot
    n = len(r) - 1
    rr = np.diff(r) * 1000 / FS
    rr_med = pd.Series(rr).rolling(31, center=True, min_periods=5).median().to_numpy()
    ea = e[r[:-1]]
    ea_med = pd.Series(ea).rolling(31, center=True, min_periods=5).median().to_numpy()
    B = pd.DataFrame(dict(t_r=r[:-1] / FS, rr_ms=rr, rr_dev=rr / rr_med, ecg_ar=ea / ea_med, act=act[r[:-1]].astype(int)))
    if hr_cnap is not None:
        B["hr_cnap"] = np.asarray(hr_cnap)[r[:-1]]
    for k, v in out.items():
        B[k] = v
    return B, dict(status="ok", n_r=len(r), pol_used=POLARITY, skew_pol_ear=pols["ear"], skew_pol_fin=pols["fin"])


def process_record(root, rec, outdir):
    import wfdb
    path = None
    for dp, _, fs in os.walk(root):
        if f"{rec}.hea" in fs:
            path = os.path.join(dp, rec); break
    if path is None:
        return dict(record=rec, status="missing")
    r = wfdb.rdrecord(path, channel_names=["ECG", "PPG_Ear", "PPG_Finger", "Activity_Annotations", "CNAP_Annotations",
                                           "Systolic_BP", "Diastolic_BP", "Heart_Rate"])
    X = {n: r.p_signal[:, i] for i, n in enumerate(r.sig_name)}
    act = np.nan_to_num(X["Activity_Annotations"]).round().astype(int)
    B, info = process_arrays(X["ECG"], X["PPG_Ear"], X["PPG_Finger"], act, X["Heart_Rate"])
    info.update(record=rec, fs=r.fs, sig_len=r.sig_len)
    if B is None:
        return info
    B.insert(0, "record", rec)
    B.to_csv(f"{outdir}/beats/{rec}.csv.gz", index=False, float_format="%.5g")
    cal = np.nan_to_num(X["CNAP_Annotations"]).round().astype(int)
    bp = bp_updates(X["Systolic_BP"], X["Diastolic_BP"], cal)
    bp.insert(0, "record", rec); bp.to_csv(f"{outdir}/bp/{rec}.csv.gz", index=False)
    sg = runs(act); sg.insert(0, "record", rec); sg.to_csv(f"{outdir}/segments/{rec}.csv", index=False)
    info["n_beats"] = len(B)
    hc = B.hr_cnap.to_numpy(); he = 60000 / B.rr_ms.to_numpy()
    okh = np.isfinite(hc) & (hc > 30) & (hc < 220)
    info["hr_ecg_vs_cnap_median_abs_bpm"] = float(np.median(np.abs(he[okh] - hc[okh]))) if okh.sum() > 20 else np.nan
    info["frac_beats_rr_plausible"] = float(B.rr_ms.between(300, 1500).mean())
    return info


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--records", required=True, help="text file, one record id per line")
    a = ap.parse_args()
    for sub in ("beats", "bp", "segments"):
        os.makedirs(f"{a.out}/{sub}", exist_ok=True)
    recs = [l.strip() for l in open(a.records) if l.strip()]
    logp = f"{a.out}/extract_log.csv"
    L = pd.read_csv(logp) if os.path.exists(logp) else pd.DataFrame()
    done = set(L[L.status == "ok"].record) if len(L) else set()           # failed records are retried on resume
    L = L[L.status == "ok"] if len(L) else L
    for rec in recs:
        if rec in done:
            continue
        t = time.time()
        try:
            info = process_record(a.root, rec, a.out)
        except Exception as ex:                                  # keep going; the log records the failure
            info = dict(record=rec, status=f"error:{type(ex).__name__}:{ex}")
        info["sec"] = round(time.time() - t, 1)
        L = pd.concat([L, pd.DataFrame([info])], ignore_index=True)
        L.to_csv(logp, index=False)                              # rewritten each record: no ragged columns
        print(rec, info.get("status"), info.get("n_beats"), info["sec"], flush=True)


if __name__ == "__main__":
    main()
