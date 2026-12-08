"""Figures for all three studies (from saved results only)."""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
R1, R2 = ROOT / "experiments/01_earlobe_vs_finger_cold_pressor/results", ROOT / "experiments/02_contact_pressure_ppg_response/results"
F1, F2 = ROOT / "experiments/01_earlobe_vs_finger_cold_pressor/figures", ROOT / "experiments/02_contact_pressure_ppg_response/figures"
F1.mkdir(exist_ok=True); F2.mkdir(exist_ok=True)
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
C = {"ear": "#257de0", "finger": "#f47230", "person": "#257de0", "session": "#00b894", "noise": "#c8c8c8", "load": "#257de0"}
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True, "axes.edgecolor": INK2})


def study2():
    S = pd.read_csv(R2 / "session_slopes.csv", dtype={"subject": str})
    H = pd.read_csv(R2 / "heterogeneity_main.csv").set_index("feature")
    # forest plot, primary feature
    d = S[S.feature == "log_amp"].copy()
    order = d.groupby("subject").slope.mean().sort_values().index
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    for i, s in enumerate(order):
        g = d[d.subject == s]
        y = i + np.linspace(-0.25, 0.25, len(g))
        ax.errorbar(g.slope, y, xerr=1.96 * g.se, fmt="o", ms=3, color=C["session"], ecolor=C["session"], alpha=.7, lw=0.8)
    h = H.loc["log_amp"]
    ax.axvline(0, color=INK2, lw=1)
    ax.axvspan(h.pi_lo, h.pi_hi, color=C["person"], alpha=.08, label="95 % prediction interval (new person-session)")
    ax.axvline(h.mu, color=C["person"], lw=2, label=f"pooled μ = {h.mu:.3f}")
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels(order, fontsize=7)
    ax.set_ylabel("Participant (sessions shown separately)")
    ax.set_xlabel("Within-session slope of ln(wrist green amplitude) per 100 load units (± 1.96 bootstrap SE)")
    ax.set_title("Study 2 — WF-PPG: session-level pressure slopes", loc="left", fontsize=10)
    ax.legend(fontsize=8, frameon=False, loc="lower right")
    fig.tight_layout()
    fig.savefig(F2 / "fig_forest_pressure_slope.png", dpi=160)
    plt.close(fig)
    # variance decomposition
    feats = ["log_amp", "log_pi", "rise_ms", "width50_ms", "area_norm", "finger_log_amp"]
    names = ["ln amplitude", "ln PI", "rise time", "width 50 %", "norm. area", "FINGER ln amp\n(control)"]
    fig, ax = plt.subplots(figsize=(7.5, 3.4))
    for i, f in enumerate(feats):
        h = H.loc[f]
        a, b = h.I2_person, h.I2_session
        ax.barh(i, a, color=C["person"])
        ax.barh(i, b, left=a, color=C["session"])
        ax.barh(i, 1 - a - b, left=a + b, color=C["noise"])
    ax.set_yticks(range(len(feats)))
    ax.set_yticklabels(names)
    ax.invert_yaxis()
    ax.set_xlim(0, 1)
    ax.set_xlabel("Share of variance in observed session slopes")
    from matplotlib.patches import Patch
    ax.legend([Patch(color=C[k]) for k in ("person", "session", "noise")],
              ["between persons (τ²p)", "between sessions within person (τ²s)", "estimation noise"],
              fontsize=8, frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.22))
    ax.set_title("Study 2 — where does pressure-response variability come from?", loc="left", fontsize=10)
    fig.tight_layout()
    fig.savefig(F2 / "fig_variance_decomposition.png", dpi=160)
    plt.close(fig)


def study1():
    T = pd.read_csv(R1 / "analysis_table.csv.gz", low_memory=False)
    d = T[(T.cohort == "NCC") & (T.activity_name == "cold_pressor") & (T.window == "cpt_30_90")].dropna(subset=["D"])
    p = d.groupby(["participant", "session"])[["dlog_ear", "dlog_finger"]].mean().groupby("participant").mean()
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.8))
    ax = axs[0]
    for _, r in p.iterrows():
        ax.plot([0, 1], [100 * (np.exp(r.dlog_ear) - 1), 100 * (np.exp(r.dlog_finger) - 1)], color=INK2, lw=0.6, alpha=.6)
    ax.scatter(np.zeros(len(p)), 100 * (np.exp(p.dlog_ear) - 1), color=C["ear"], s=14, zorder=3)
    ax.scatter(np.ones(len(p)), 100 * (np.exp(p.dlog_finger) - 1), color=C["finger"], s=14, zorder=3)
    ax.axhline(0, color=INK2, lw=1)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Earlobe", "Finger"]); ax.set_xlim(-0.4, 1.4)
    ax.set_ylabel("Pulse amplitude change vs baseline (%)\ncold pressor, 30–90 s")
    ax.set_title(f"Per participant (n = {len(p)})", loc="left", fontsize=10)
    # maneuvers + sham
    ax = axs[1]
    T2 = T[T.cohort == "NCC"]
    items = [("cold_pressor", "cpt_30_90", "Cold pressor"), ("breath_hold", "whole", "Breath hold"),
             ("exercise", "whole", "Exercise")]
    for i, (act, win, lab) in enumerate(items):
        q = T2[(T2.activity_name == act) & (T2.window == win)].dropna(subset=["D"])
        v = q.groupby(["participant", "session"]).D.mean().groupby("participant").mean()
        if len(v) < 3:
            continue
        rng = np.random.default_rng(0)
        bs = [v.sample(len(v), replace=True, random_state=int(rng.integers(1e9))).mean() for _ in range(2000)]
        ax.errorbar(v.mean(), i, xerr=[[v.mean() - np.percentile(bs, 2.5)], [np.percentile(bs, 97.5) - v.mean()]],
                    fmt="o", color=C["ear"] if act != "sham" else INK2, ms=6)
        ax.text(0.98, i - 0.22, f"n = {len(v)}", fontsize=7, color=INK2, ha="right", transform=ax.get_yaxis_transform())
    ax.axvline(0, color=INK2, lw=1)
    ax.set_yticks(range(len(items))); ax.set_yticklabels([x[2] for x in items]); ax.set_ylim(len(items) - 0.5, -0.6)
    ax.set_xlabel("D = Δln A(ear) − Δln A(finger)  (mean, 95 % CI)")
    ax.set_title("Ear − finger difference by maneuver", loc="left", fontsize=10)
    fig.suptitle("Study 1 — Auricle: earlobe vs finger PPG amplitude responses", x=0.01, ha="left", fontsize=10.5)
    fig.tight_layout()
    fig.savefig(F1 / "fig_ear_vs_finger_cold_pressor.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    for name in (sys.argv[1:] or ["study1", "study2"]):
        globals()[name]()
    print(sorted(p.name for p in [*F1.glob("*.png"), *F2.glob("*.png")]))
