import numpy as np
from earlobe_ppg.auricle_extract import FS, baseline_window, stimulus_windows


def test_clean_baseline_is_60s_ending_10s_before_onset():
    act = np.zeros(400 * FS, dtype=int)
    onset = 200 * FS
    s, e, L = baseline_window(act, onset)
    assert e == onset - 10 * FS and s == onset - 70 * FS and L == 60.0


def test_baseline_truncated_after_prior_maneuver_and_rejected_if_short():
    act = np.zeros(400 * FS, dtype=int)
    onset = 200 * FS
    act[150 * FS:155 * FS] = 2  # Valsalva ending 35 s before baseline end
    s, e, L = baseline_window(act, onset)
    assert s == 155 * FS and L == 35.0 and not np.isin(act[s:e], (1, 2, 3, 4)).any()
    act[165 * FS:170 * FS] = 1  # leaves only 20 s clean -> rejected
    assert baseline_window(act, onset) is None


def test_cold_pressor_primary_window_never_overlaps_baseline():
    w = stimulus_windows(4, 1000 * FS, 1180 * FS)
    assert w["cpt_30_90"] == (1030 * FS, 1090 * FS)
    assert w["cpt_90_180"][1] <= 1180 * FS
