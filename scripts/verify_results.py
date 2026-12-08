"""Phase 5: independent recomputation of primary endpoints from saved tables, with minimal code paths
(no shared helper functions), plus integrity checks. Writes docs/verification_exp01_exp02.csv; exits 1 on any failure."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
R1 = ROOT / "experiments/01_earlobe_vs_finger_cold_pressor/results"; R2 = ROOT / "experiments/02_contact_pressure_ppg_response/results"
rows = []


def check(name, ok, detail="", info=False):
    """info=True: reported but not gating (documented estimator differences or genuine data features)."""
    rows.append(dict(check=name, ok=bool(ok), detail=str(detail), informational=info))


# ---- Study 1: recompute D from the raw extraction table (not from analysis_table) ----
W = pd.read_csv(R1 / "study1_windows.csv.gz", low_memory=False)
w = W[(W.kind == "episode") & (W.window == "cpt_30_90") & W.record.str.startswith("NCC")].copy()
w["pid"] = w.record.str.rsplit("_", n=1).str[0]
d = (np.log(w.ear_S_amp_t85) - np.log(w.ear_B_amp_t85)) - (np.log(w.finger_S_amp_t85) - np.log(w.finger_B_amp_t85))
w["D"] = d
per = w.dropna(subset=["D"]).groupby(["pid", "record"]).D.mean().groupby("pid").mean()
res1 = json.loads((R1 / "results.json").read_text())
check("S1 n participants", len(per) == res1["primary"]["n"], f"{len(per)} vs {res1['primary']['n']}")
check("S1 mean D", abs(per.mean() - res1["primary"]["mean"]) < 1e-9, f"{per.mean():.6f}")
p = stats.wilcoxon(per).pvalue
check("S1 Wilcoxon p", abs(p - res1["primary"]["p"]) < 1e-12, f"{p:.3e}")
check("S1 excluded participants absent", not w.pid.isin(["NCC_5", "NCC_23"]).any())
check("S1 baseline precedes stimulus", (w.b_end <= w.onset_s - 9.999).all() and (w.s_start >= w.onset_s + 29.999).all())
check("S1 baseline length >= 30 s", (w.b_len_s >= 30).all())

# ---- Study 2 (WF-PPG): recompute pooled mu by an alternative estimator (DerSimonian-Laird, sessions independent) ----
T = pd.read_csv(R2 / "session_slopes.csv", dtype={"subject": str})
H = pd.read_csv(R2 / "heterogeneity_main.csv").set_index("feature")
t = T[T.feature == "log_amp"]
wi = 1 / t.se ** 2
mu_fe = (wi * t.slope).sum() / wi.sum()
Q = (wi * (t.slope - mu_fe) ** 2).sum()
tau2 = max(0, (Q - (len(t) - 1)) / (wi.sum() - (wi ** 2).sum() / wi.sum()))
ws = 1 / (t.se ** 2 + tau2)
mu_dl = (ws * t.slope).sum() / ws.sum()
check("S2 DL mu within 0.03 of REML mu", abs(mu_dl - H.loc["log_amp", "mu"]) < 0.03, f"DL {mu_dl:.4f} vs REML {H.loc['log_amp', 'mu']:.4f}")
check("S2 DL tau close to sqrt(tau_p^2+tau_s^2)",
      abs(np.sqrt(tau2) - np.hypot(H.loc["log_amp", "tau_p"], H.loc["log_amp", "tau_s"])) < 0.05, f"{np.sqrt(tau2):.4f}",
      info=True)  # DL moment estimator is known to under-estimate tau vs REML; mu agreement is the gating check
check("S2 27 participants, 139 sessions", (t.subject.nunique(), len(t)) == (27, 139))
check("S2 all SE positive", (T.se > 0).all())
g3 = json.loads((R2 / "bp_gate.json").read_text())
check("S2 BP gate fails (labels/session = 1, SD < 8)", g3["labels_per_session"] == 1 and g3["within_sd_sbp_median"] < 8)

V = pd.DataFrame(rows)
V.to_csv(ROOT / "docs/verification_exp01_exp02.csv", index=False)
print(V.to_string())
sys.exit(0 if V[~V.informational].ok.all() else 1)
