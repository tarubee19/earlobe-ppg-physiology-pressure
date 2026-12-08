import numpy as np
from auricle_pat.extract import process_arrays, FS


def synth(n_beats=120, pat_ear=250, pat_fin=310, noise=0.01, flip_ear=False, bad=(), seed=0):
    rng = np.random.default_rng(seed)
    rr = (800 + rng.normal(0, 25, n_beats)).astype(int)
    r = 2000 + np.cumsum(rr)
    N = int(r[-1] + 2000)
    ecg = np.zeros(N)
    for k in r:
        ecg[k - 15:k + 15] += np.exp(-0.5 * ((np.arange(-15, 15)) / 5.0) ** 2)
    ecg += rng.normal(0, 0.02, N)
    t = np.arange(-300, 1200)
    shape = 1 / (1 + np.exp(-t / 25.0)) * np.exp(-np.clip(t, 0, None) / 350.0)
    true_k = int(np.argmax(np.gradient(shape))) - 300      # location of the max slope relative to the nominal upstroke time
    def ppg(pat):
        x = np.zeros(N)
        for j, k in enumerate(r):
            s = k + pat - 300
            if s + len(t) < N:
                x[s:s + len(t)] += shape * (1.0 if j not in bad else 0.0)
        return x + rng.normal(0, noise, N)
    ear = ppg(pat_ear); fin = ppg(pat_fin)
    for j in bad:                                         # replace by noise bursts
        ear[r[j] : r[j] + 700] += rng.normal(0, 0.4, 700)
    if flip_ear:
        ear = -ear
    act = np.zeros(N, int)
    return ecg, ear, fin, act, r, true_k


def test_recovers_pat_and_intersite_difference():
    ecg, ear, fin, act, r, k = synth()
    B, info = process_arrays(ecg, ear, fin, act)
    assert info["status"] == "ok"
    pe, pf = B.pat_ear.median(), B.pat_fin.median()
    assert abs(pe - (250 + k)) < 10 and abs(pf - (310 + k)) < 10   # small common filter bias, cancels in differences
    assert abs((pf - pe) - 60) < 4                        # the inter-site difference is recovered
    assert B.pat_ear.std() < 8


def test_fixed_polarity_and_heuristic_audit():
    a = process_arrays(*synth()[:4])[0]
    b, info = process_arrays(*synth(flip_ear=True)[:4])
    assert info["skew_pol_ear"] == -1 and info["pol_used"] == 1      # heuristic sees the flip; fixed polarity is used
    assert abs(a.pat_ear.median() - b.pat_ear.median()) > 50          # so an inverted channel shows up as implausible timing


def test_corrupted_beats_have_low_morphology_quality():
    bad = set(range(30, 40))
    B, _ = process_arrays(*synth(bad=bad)[:4])
    assert B.tc_ear.iloc[30:40].median() < 0.5 * B.tc_ear.drop(B.index[30:40]).median() or B.tc_ear.iloc[30:40].median() < 0.8
    assert B.tc_ear.drop(B.index[30:40]).median() > 0.95


def test_foot_precedes_upslope_and_keeps_intersite_difference():
    ecg, ear, fin, act, r, k = synth()
    B, _ = process_arrays(ecg, ear, fin, act, hr_cnap=np.full(len(ecg), 75.0))
    assert (B.foot_ear.median() < B.pat_ear.median()) and (B.foot_fin.median() < B.pat_fin.median())
    assert abs((B.foot_fin.median() - B.foot_ear.median()) - 60) < 5
    assert abs(B.hr_cnap.iloc[0] - 75.0) < 1e-9
