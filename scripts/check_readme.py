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

# ---- 3. experiment READMEs and the Experiment 3 report ----
import subprocess
def need_in(path, texts, why):
    body = path.read_text() if path.suffix != ".pdf" else subprocess.run(["pdftotext", "-layout", str(path), "-"],
                                                                         capture_output=True, text=True).stdout
    for t in texts:
        if t not in body:
            fails.append(f"{path.relative_to(ROOT)} does not contain '{t}' ({why})")
m = lambda x, d=2: f"{x:.{d}f}".replace("-", "−")
r1md = E1 / "README.md"
need_in(r1md, [f"**{p['mean']:.3f} ({p['ci_lo']:.3f}–{p['ci_hi']:.3f})**", f"Hodges–Lehmann {p['hl']:.3f}",
               f"{m(fin['mean'], 3)} (95 % CI {m(fin['ci_lo'], 3)} to {m(fin['ci_hi'], 3)})", f"fell in {fin['n_neg']}/39",
               f"D = {r1['sham']['mean']:.2f} ({r1['sham']['ci_lo']:.2f}–{r1['sham']['ci_hi']:.2f}), n = {r1['sham']['n']}"], "Exp1 README")
S1 = pd.read_csv(E1 / "results/secondary_S1_maneuvers.csv").set_index("activity")
need_in(r1md, [f"Exercise D = {S1.loc['exercise', 'mean']:.2f} ({S1.loc['exercise', 'ci_lo']:.2f}–{S1.loc['exercise', 'ci_hi']:.2f})",
               f"Valsalva (p_holm = {S1.loc['valsalva', 'p_holm']:.2f})"], "Exp1 secondary")
S2 = pd.read_csv(E1 / "results/secondary_S2_morphology.csv")
need_in(r1md, [f"smallest p_holm = {S2.p_holm.min():.2f}"], "Exp1 morphology")
r2md = E2 / "README.md"
need_in(r2md, [f"**{m(h.mu, 3)} ± {h.se_mu:.3f} ln units per 100 load units**", f"{h.tau_p:.3f} ({h.tau_p_lo:.0f}–{h.tau_p_hi:.3f})",
               f"{h.tau_s:.3f} ({h.tau_s_lo:.3f}–{h.tau_s_hi:.3f})", f"{100 * h.I2_person:.1f} % / {100 * h.I2_session:.1f} %",
               f"{int(h.n_sessions_neg)}/{int(h.n_sessions)} sessions negative", f"{m(h.pi_lo)} to +{h.pi_hi:.2f}"], "Exp2 README")
f2 = H[H.feature == "finger_log_amp"].iloc[0]
need_in(r2md, [f"μ = {m(f2.mu, 3)}, p = {f2.p:.2f}"], "Exp2 finger control")
g = json.loads((E2 / "results/bp_gate.json").read_text())
r3md = E3 / "README.md"
rows = [f"| {m(r.within)} | {m(r.within_lo)} to {m(r.within_hi)} |" for r in P.itertuples()]
need_in(r3md, [x.replace("| −3.19 |", "| **−3.19** |") for x in rows], "Exp3 primary table")
need_in(r3md, [f"−{-a.slope:.2f} (−{-a.lo:.2f} to −{-a.hi:.2f})", f"{m(inf['loo_min'])} and {m(inf['loo_max'])}",
               f"PAT + HR + phase: {L.loc['PAT+HR+phase', 'rmse']:.1f} mmHg"], "Exp3 README")
c = json.loads((E3 / "results/results.json").read_text())["lopo"]["ear"]["comparisons"]["HR+phase_minus_PAT+HR+phase_mse"]
need_in(r3md, [f"MSE gain {c['mean']:.1f}, CI {m(c['lo'], 1)} to {c['hi']:.1f}"], "Exp3 H5")
need_in(E3 / "report/pat_bp_tracking_report.pdf", ["−3.19", "−4.10 to −2.28", "3 × 10", "−2.23 (−3.73 to −0.92)", "16.6", "2,516"], "Exp3 report PDF")

fig_src = ROOT / "scripts/make_overview_figures.py"
need_in(fig_src, [f"D = {p['mean']:.2f} ({p['ci_lo']:.2f}–{p['ci_hi']:.2f})", f"{p['n_pos']}/{p['n']} participants",
                  f"−{round(100 * (1 - math.exp(h.mu)))} % amplitude", f"~{round(100 * h.I2_session)} % of response",
                  f"~{round(100 * h.I2_person)} % people", f"−{-e.within:.1f} mmHg SBP per 10 ms",
                  f"(CI −{-e.within_lo:.1f} to −{-e.within_hi:.1f})"], "overview figure text")

print(f"links checked: {n_links}")
print("\n".join(fails) if fails else "all README links resolve and all headline numbers match the result files")
sys.exit(1 if fails else 0)
