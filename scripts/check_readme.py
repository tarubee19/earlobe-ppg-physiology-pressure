"""Check the README files against the repository.

1. Every relative link and image path in every README.md resolves to an existing file or folder.
2. Every headline number quoted in the top-level README is recomputed from the experiments' result files.
Exit 1 on any failure.
"""
import json, re, sys
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
E1, E2, E3 = (ROOT / "experiments" / d for d in
              ("01_earlobe_vs_finger_cold_pressor", "02_contact_pressure_ppg_response", "03_earlobe_pat_bp_tracking"))
fails = []

# ---- 1. links ----
n_links = 0
for md in [ROOT / "README.md", ROOT / "docs/README.md", *ROOT.glob("experiments/*/README.md")]:
    for target in re.findall(r"\]\(([^)#\s]+)(?:#[^)]*)?\)", md.read_text()):
        if target.startswith(("http://", "https://", "mailto:")):
            continue
        n_links += 1
        if not (md.parent / target).resolve().exists():
            fails.append(f"broken link in {md.relative_to(ROOT)}: {target}")

# ---- 2. numbers ----
readme = ROOT.joinpath("README.md").read_text()
def need(text, why):
    if text not in readme:
        fails.append(f"README does not contain '{text}' ({why})")

r1 = json.loads((E1 / "results/results.json").read_text())
p = r1["primary"]; ear, fin = r1["primary_components"]["ear"], r1["primary_components"]["finger"]
need(f"D = **{p['mean']:.2f}** ({p['ci_lo']:.2f}–{p['ci_hi']:.2f})", "Exp1 D and CI")
need(f"**{p['n_pos']}/{p['n']}**", "Exp1 participants positive")
need(f"−{round(100 * (1 - 2.718281828 ** fin['mean']))} %", "Exp1 finger % change")
need(f"+{round(100 * (2.718281828 ** ear['mean'] - 1))} %", "Exp1 ear % change")
need(f"D = {r1['sham']['mean']:.2f}", "Exp1 rest-period control")

H = pd.read_csv(E2 / "results/heterogeneity_main.csv")
h = H[(H.feature == "log_amp") & (H.analysis == "primary_spec")].iloc[0]
import math
need(f"**−{round(100 * (1 - math.exp(h.mu)))} % per 100 load units**", "Exp2 pooled effect")
need(f"(−{round(100 * (1 - math.exp(h.mu - 1.96 * h.se_mu)))} to −{round(100 * (1 - math.exp(h.mu + 1.96 * h.se_mu)))} %)", "Exp2 CI")
need(f"**~{round(100 * h.I2_session)} %**", "Exp2 session share")
need(f"**~{round(100 * h.I2_person)} %**", "Exp2 person share")
need(f"{int(h.n_persons)} participants, {int(h.n_sessions)} sessions", "Exp2 sample")

P = pd.read_csv(E3 / "results/phase2/primary_within_between.csv")
e = P[(P.site == "ear") & (P.y == "sbp")].iloc[0]
need(f"**{-e.within:.1f} mmHg higher SBP** ({-e.within_hi:.1f}–{-e.within_lo:.1f})", "Exp3 slope and CI")
need(f"Holm p = {e.p_holm:.0e}".replace("e-", " × 10⁻").replace("10⁻11", "10⁻¹¹"), "Exp3 Holm p")
need(f"in {round(e.frac_rho_neg * e.n_part)} of {int(e.n_part)} participants", "Exp3 negative correlations")
need(f"{int(e.n_win):,} earlobe windows", "Exp3 window count")
A = pd.read_csv(E3 / "results/phase2/hr_phase_adjusted_slopes.csv"); a = A[(A.site == "ear") & (A.y == "sbp")].iloc[0]
need(f"**{-a.slope:.1f}** ({-a.hi:.1f}–{-a.lo:.1f})", "Exp3 adjusted slope")
inf = json.loads((E3 / "results/results.json").read_text())["influence"]["ear"]
need(f"({inf['loo_max']:.1f} to {inf['loo_min']:.1f} mmHg per 10 ms)".replace('-', '−'), "Exp3 leave-one-out range")
L = pd.read_csv(E3 / "results/phase4/lopo_ear.csv").set_index("model")
need(f"RMSE {L.loc['PAT+HR+phase', 'rmse']:.1f} vs {L.loc['HR+phase', 'rmse']:.1f} mmHg", "Exp3 held-out RMSE")

print(f"links checked: {n_links}")
print("\n".join(fails) if fails else "all README links resolve and all headline numbers match the result files")
sys.exit(1 if fails else 0)
