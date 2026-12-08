import numpy as np
from synth import make
from auricle_pat import windows as W, models as M, evaluate as E


def windows(beta=-3.0, **kw):
    B, bp, seg = make(beta=beta, **kw)
    Bf = W.flag_valid(B)
    return W.build_windows(Bf, bp, seg), (B, bp, seg)


def test_quality_estimator_reduces_window_mad():
    Wd, _ = windows()
    d = W.select(Wd, "ear")
    assert len(d) > 300
    assert d.mad_B_ear.median() < d.mad_A_ear.median()
    assert d.mad_C_ear.median() < d.mad_A_ear.median()
    assert d.mad_B_ear.quantile(0.9) < d.mad_A_ear.quantile(0.9)
    assert set(["cpt_baseline", "cpt_stimulus", "cpt_recovery"]) <= set(Wd.phase)


def test_within_slope_recovered_and_between_separated():
    Wd, _ = windows(beta=-3.0)
    d = W.select(Wd, "ear")
    r = M.fit(d, "B_ear", "sbp", n_boot=300)
    assert r["fe_hi"] < 0 and r["within_hi"] < 0
    assert -4.5 < r["within"] < -1.5
    assert r["frac_rho_neg"] > 0.8
    assert r["between"] * r["within"] <= 0 or abs(r["between"]) < 2   # between-person slope is not the within-person slope


def test_null_has_no_negative_within_slope_claim():
    Wd, _ = windows(beta=0.0, seed=3)
    d = W.select(Wd, "ear")
    r = M.fit(d, "B_ear", "sbp", n_boot=300)
    assert not (r["fe_hi"] < 0)                       # CI must not exclude zero on the negative side by construction


def test_holm_and_gates():
    p = M.holm([0.001, 0.02, 0.5])
    assert np.allclose(p, [0.003, 0.04, 0.5])
    Wd, _ = windows()
    g = E.gates(Wd)
    assert g["ear_participants_ge30_windows"] == 14 and g["G6_pass"] and not g["go"]   # 14 < 30 participants required


def test_lopo_pat_adds_beyond_hr_and_phase_only_when_signal_exists():
    Wd, _ = windows(beta=-3.0)
    d = W.select(Wd, "ear")
    t, comp, info = E.lopo(d, "B_ear", n_boot=500)
    c = comp["HR+phase_minus_PAT+HR+phase_mse"]
    assert c["lo"] > 0                                # PAT helps held-out RMSE when it carries BP signal
    assert info["n_part"] == 14


def test_split_half_and_matched_coverage():
    Wd, _ = windows()
    d = W.select(Wd, "ear")
    sh = E.split_half(d, "ear")
    assert 0 < sh["precision_sd_ms"] < 10 and sh["reliability"] > 0.9
    mc = E.matched_coverage(d, "ear", n_rand=50)
    assert list(mc.coverage) == [1.0, 0.75, 0.5]
    assert mc.n_win.iloc[2] < mc.n_win.iloc[0]
