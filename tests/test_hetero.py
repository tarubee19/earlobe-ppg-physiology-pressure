"""REML recovery on simulated slopes with known tau (protocol Phase 5)."""
import numpy as np
from earlobe_ppg.hetero import fit

def sim(tp, ts, n_p=40, n_s=5, se=0.05, seed=0):
    r = np.random.default_rng(seed)
    g = np.repeat(np.arange(n_p), n_s)
    y = -0.3 + r.normal(0, tp, n_p)[g] + r.normal(0, ts, n_p * n_s) + r.normal(0, se, n_p * n_s)
    return y, np.full(len(y), se), g

def test_recovers_person_and_session_tau():
    y, se, g = sim(0.2, 0.1)
    R = fit(y, se, g)
    assert abs(R["mu"] + 0.3) < 0.1 and abs(R["tau_p"] - 0.2) < 0.08 and abs(R["tau_s"] - 0.1) < 0.05

def test_pure_noise_gives_small_tau():
    y, se, g = sim(0.0, 0.0, se=0.1, seed=3)
    R = fit(y, se, g)
    assert R["tau_p"] < 0.05 and R["tau_s"] < 0.05 and R["I2_total"] < 0.2
