"""Figures for the report (from results/ only)."""
import json, os
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt

os.makedirs("figures", exist_ok=True)
C = {"ear": "#2a6fdb", "fin": "#d9822b", "diff": "#6b6b6b"}; NAME = {"ear": "Earlobe PAT", "fin": "Finger PAT", "diff": "Ear − finger ΔPAT"}
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.titleweight": "bold",
                     "axes.titlesize": 11, "figure.dpi": 150})
W = pd.read_csv("results/phase1/windows.csv.gz")

# Fig 1: within-person PAT vs SBP (participant-demeaned), ear and finger
fig, ax = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
P = pd.read_csv("results/phase2/primary_within_between.csv")
for a, s in zip(ax, ("ear", "fin")):
    d = W[W[f"n_valid_{s}"] >= 20][["subject", f"B_{s}", "sbp"]].dropna()
    xd = d[f"B_{s}"] - d.groupby("subject")[f"B_{s}"].transform("mean"); yd = d.sbp - d.groupby("subject").sbp.transform("mean")
    a.scatter(xd, yd, s=4, alpha=0.18, color=C[s], lw=0)
    r = P[(P.site == s) & (P.y == "sbp")].iloc[0]
    xs = np.linspace(-60, 60, 50); a.plot(xs, r.within * xs / 10, color="black", lw=2)
    a.set_xlim(-70, 70); a.set_ylim(-50, 60); a.axhline(0, color="#ccc", lw=0.8); a.axvline(0, color="#ccc", lw=0.8)
    a.set_xlabel(f"{NAME[s]} − participant mean (ms)")
    a.set_title(f"{NAME[s]}: {r.within:.2f} mmHg per 10 ms\n(95% CI {r.within_lo:.2f} to {r.within_hi:.2f}; {int(r.n_win)} windows, {int(r.n_part)} participants)", fontsize=9.5)
ax[0].set_ylabel("SBP − participant mean (mmHg)")
fig.suptitle("Within-person association of pulse arrival time with systolic BP (30-s windows)", fontweight="bold")
fig.tight_layout(); fig.savefig("figures/fig1_within_person_pat_sbp.png"); plt.close(fig)

# Fig 2: forest of within-person slopes (primary, HR+phase adjusted) and between-person slopes
A = pd.read_csv("results/phase2/hr_phase_adjusted_slopes.csv")
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
for a, y in zip(ax, ("sbp", "dbp")):
    lab = []
    for i, s in enumerate(("ear", "fin", "diff")):
        r = P[(P.site == s) & (P.y == y)].iloc[0]; ad = A[(A.site == s) & (A.y == y)].iloc[0]
        yy = 2 - i
        a.errorbar(r.within, yy + 0.15, xerr=[[r.within - r.within_lo], [r.within_hi - r.within]], fmt="o", color=C[s], capsize=3)
        a.errorbar(ad.slope, yy - 0.15, xerr=[[ad.slope - ad.lo], [ad.hi - ad.slope]], fmt="s", mfc="white", color=C[s], capsize=3)
        a.text(a.get_xlim()[1] if False else 3.6, yy, f"p_Holm={r.p_holm:.1g}", va="center", fontsize=8)
        lab.append(NAME[s])
    a.axvline(0, color="#999", lw=1); a.set_yticks([2, 1, 0]); a.set_yticklabels(lab); a.set_xlim(-7, 5)
    a.set_xlabel(f"Within-person slope ({y.upper()} mmHg per 10 ms)"); a.set_title(y.upper())
ax[0].plot([], [], "ko", label="Mixed model (primary)"); ax[0].plot([], [], "ks", mfc="white", label="Adjusted for HR + phase (bootstrap CI)")
fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=2, fontsize=8.5, frameon=False)
fig.suptitle("Within-person PAT–BP slopes, 40 participants (Holm over the six primary models)", fontweight="bold")
fig.tight_layout(rect=(0, 0.07, 1, 1)); fig.savefig("figures/fig2_slope_forest.png"); plt.close(fig)

# Fig 3: phase means (participant-demeaned) of ear PAT, finger PAT and SBP
order = ["rest", "cpt_baseline", "cpt_stimulus", "cpt_recovery", "valsalva", "breath_hold", "exercise"]
lbl = ["Rest", "CPT\nbaseline", "CPT\nstimulus", "CPT\nrecovery", "Valsalva", "Breath\nhold", "Exercise"]
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
for s in ("ear", "fin"):
    d = W[W[f"n_valid_{s}"] >= 20].copy(); d["v"] = d[f"B_{s}"] - d.groupby("subject")[f"B_{s}"].transform("mean")
    m = d.groupby(["phase", "subject"]).v.mean().groupby("phase").agg(["mean", "sem", "count"]).reindex(order)
    ax[0].errorbar(np.arange(len(order)) + (-0.1 if s == "ear" else 0.1), m["mean"], yerr=1.96 * m["sem"], fmt="o-", color=C[s], label=NAME[s], capsize=2, lw=1.5)
d = W.copy(); d["v"] = d.sbp - d.groupby("subject").sbp.transform("mean")
m = d.groupby(["phase", "subject"]).v.mean().groupby("phase").agg(["mean", "sem"]).reindex(order)
ax[1].errorbar(np.arange(len(order)), m["mean"], yerr=1.96 * m["sem"], fmt="o-", color="#333", capsize=2, lw=1.5)
for a, t, yl in ((ax[0], "Pulse arrival time by phase", "PAT − participant mean (ms)"), (ax[1], "CNAP systolic BP by phase", "SBP − participant mean (mmHg)")):
    a.set_xticks(range(len(order))); a.set_xticklabels(lbl, fontsize=8); a.axhline(0, color="#ccc", lw=0.8); a.set_title(t); a.set_ylabel(yl)
ax[0].legend(frameon=False, fontsize=8)
fig.text(0.5, -0.02, "Means of participant-level means ± 95% CI. Exercise windows are post-exercise recordings in Auricle.", ha="center", fontsize=8)
fig.tight_layout(); fig.savefig("figures/fig3_phase_response.png", bbox_inches="tight"); plt.close(fig)

# Fig 4: reliability-aware comparison (matched coverage) and held-out evaluation
mc = pd.read_csv("results/phase3/matched_coverage_abstention.csv")
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for s in ("ear", "fin"):
    q = mc[mc.site == s]
    ax[0].plot(q.coverage * 100, q.t_quality.abs(), "o-", color=C[s], label=f"{NAME[s]}: quality-ranked abstention")
    ax[0].fill_between(q.coverage * 100, q.t_random_lo.abs(), q.t_random_hi.abs(), color=C[s], alpha=0.15, label=f"{NAME[s]}: random removal (95%)")
ax[0].set_xlabel("Windows retained (%)"); ax[0].set_ylabel("|t| of within-person SBP slope"); ax[0].invert_xaxis()
ax[0].set_title("Abstention vs random removal at matched coverage"); ax[0].legend(fontsize=7, frameon=False)
models = ["zero_change", "HR", "phase", "HR+phase", "PAT", "PAT+HR+phase"]; ml = ["Zero\nchange", "HR", "Phase", "HR +\nphase", "PAT", "PAT + HR\n+ phase"]
for i, s in enumerate(("ear", "fin")):
    L = pd.read_csv(f"results/phase4/lopo_{s}.csv").set_index("model").reindex(models)
    ax[1].plot(np.arange(len(models)) + (i - 0.5) * 0.2, L.rmse, "o", ms=7, color=C[s], label=NAME[s])
ax[1].set_xticks(range(len(models))); ax[1].set_xticklabels(ml, fontsize=8); ax[1].grid(axis="y", color="#eee")
ax[1].set_ylabel("Held-out RMSE of ΔSBP (mmHg)"); ax[1].set_title("Leave-one-participant-out ΔSBP tracking"); ax[1].legend(fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig("figures/fig4_quality_and_lopo.png"); plt.close(fig)

# Fig 5: robustness of the ear–SBP slope
S = pd.read_csv("results/phase4/sensitivity_ear_sbp.csv")
fig, a = plt.subplots(figsize=(7, 4))
yy = np.arange(len(S))[::-1]
a.errorbar(S.within, yy, xerr=[S.within - S.within_lo, S.within_hi - S.within], fmt="o", color=C["ear"], capsize=3)
a.axvline(0, color="#999"); a.axvline(S.within.iloc[0], color=C["ear"], ls=":", lw=1)
a.set_yticks(yy); a.set_yticklabels(S.analysis.str.replace("_", " ")); a.set_xlabel("Ear PAT within-person SBP slope (mmHg per 10 ms, 95% CI)")
a.set_title("Robustness of the earlobe PAT–SBP slope"); fig.tight_layout(); fig.savefig("figures/fig5_sensitivity.png"); plt.close(fig)
print(sorted(os.listdir("figures")))
