"""Two explanatory figures for the top-level README (docs/figures/).

research_overview.png  how the three experiments relate to earlobe-cuff BP sensing (numbers copied from the
                       experiments' result files; checked by scripts/check_readme_numbers.py)
pat_schematic.png      what pulse arrival time measures. SCHEMATIC: idealised waveforms, not recorded data.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

OUT = Path(__file__).resolve().parents[1] / "docs" / "figures"
OUT.mkdir(parents=True, exist_ok=True)
EAR, FIN, INK, MUTED, LINE = "#2a6fdb", "#d9822b", "#1f2328", "#57606a", "#d0d7de"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})


def box(ax, x, y, w, h, title, lines, accent, tag=None):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.02", fc="white", ec=LINE, lw=1.2))
    ax.add_patch(FancyBboxPatch((x, y + h - 0.012), w, 0.012, boxstyle="square,pad=0", fc=accent, ec="none"))
    if tag:
        ax.text(x + 0.018, y + h - 0.045, tag.upper(), fontsize=7.2, color=accent, fontweight="bold", va="top")
    ax.text(x + 0.018, y + h - (0.085 if tag else 0.045), title, fontsize=10.2, fontweight="bold", color=INK, va="top")
    yy = y + h - (0.15 if tag else 0.11)
    for ln in lines:
        bold = ln.startswith("**")
        ax.text(x + 0.018, yy, ln.strip("*"), fontsize=8.4, color=INK if bold else MUTED, va="top",
                fontweight="bold" if bold else "normal")
        yy -= 0.05


def overview():
    fig, ax = plt.subplots(figsize=(13, 5.8))
    ax.set_xlim(-0.025, 1.025); ax.set_ylim(0, 1); ax.axis("off")
    ax.text(0.0, 0.985, "What an earlobe-cuff BP sensor relies on, and what each experiment tests", fontsize=13,
            fontweight="bold", color=INK, va="top")
    w, h, y = 0.31, 0.53, 0.33
    box(ax, 0.00, y, w, h, "1  Earlobe vs finger PPG",
        ["Is the earlobe pulse spared by", "sympathetic vasoconstriction?", "",
         "Auricle · 39 participants · cold pressor",
         "**Finger amplitude −55 %; earlobe +3 %**", "**Ear−finger D = 0.83 (0.70–0.97),**", "**positive in 39/39 participants**"],
        EAR, "strongest physiological result")
    box(ax, 0.345, y, w, h, "2  PPG under contact pressure",
        ["How reproducible is the pressure", "response across people and sessions?", "",
         "WF-PPG · 27 participants · 139 sessions",
         "**−25 % amplitude per 100 load units**", "**(−30 to −19 %); ~80 % of response**", "**variability between sessions, ~1 % people**"],
        FIN, "pressure-mechanism result")
    box(ax, 0.69, y, w, h, "3  Earlobe PAT and blood pressure",
        ["Does earlobe pulse timing track", "within-person BP changes?", "",
         "Auricle · 40 participants · ECG + CNAP",
         "**−3.2 mmHg SBP per 10 ms PAT**", "**(CI −4.1 to −2.3), Holm p = 3×10⁻¹¹;**", "**needs per-person calibration**"],
        "#1a7f37", "most BP-relevant result")
    # target
    ax.add_patch(FancyBboxPatch((0.03, 0.02), 0.94, 0.16, boxstyle="round,pad=0.012,rounding_size=0.02", fc="#f6f8fa", ec=LINE))
    ax.text(0.5, 0.135, "Target direction: wearable earlobe cuff, PPG under controlled pressure, individualised BP-trend estimation",
            ha="center", fontsize=10, fontweight="bold", color=INK)
    ax.text(0.5, 0.075, "Not tested here: earlobe PPG under controlled cuff pressure with a BP reference. "
            "The experiments motivate that work; they do not validate a device.", ha="center", fontsize=8.6, color=MUTED)
    for x in (0.155, 0.5, 0.845):
        ax.annotate("", xy=(x, 0.19), xytext=(x, y - 0.01), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=1.2))
    fig.savefig(OUT / "research_overview.png", dpi=170, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def pat_schematic():
    t = np.linspace(-80, 520, 3000)
    ecg = 1.0 * np.exp(-0.5 * (t / 6) ** 2) - 0.18 * np.exp(-0.5 * ((t - 18) / 7) ** 2) + 0.22 * np.exp(-0.5 * ((t - 300) / 40) ** 2)
    pep, arrival = 80, 270                 # illustrative values only
    s = (t - arrival) / 28
    ppg = 1 / (1 + np.exp(-s)) * np.exp(-np.clip(t - arrival, 0, None) / 330)
    fig, ax = plt.subplots(2, 1, figsize=(9, 4.3), sharex=True, gridspec_kw=dict(hspace=0.12))
    ax[0].plot(t, ecg, color=INK, lw=1.6); ax[1].plot(t, ppg, color=EAR, lw=2)
    ax[0].set_ylabel("ECG", color=INK); ax[1].set_ylabel("Earlobe PPG", color=EAR)
    for a in ax:
        a.set_yticks([]); [a.spines[k].set_visible(False) for k in ("top", "right", "left")]
        a.axvline(0, color=MUTED, ls=":", lw=1); a.axvline(arrival, color=MUTED, ls=":", lw=1)
    k = np.argmax(np.gradient(ppg)); ax[1].plot(t[k], ppg[k], "o", color=EAR, ms=6)
    ax[1].annotate("maximum upslope\n(arrival marker)", (t[k], ppg[k]), (t[k] + 45, ppg[k] - 0.25), fontsize=8.5, color=EAR,
                   arrowprops=dict(arrowstyle="-", color=EAR, lw=0.8))
    ax[0].annotate("R-peak", (0, 1.0), (25, 0.9), fontsize=8.5, color=INK)
    y0 = 0.62
    ax[1].annotate("", xy=(arrival, y0 + 0.28), xytext=(0, y0 + 0.28), arrowprops=dict(arrowstyle="<|-|>", color=INK, lw=1.3))
    ax[1].text(arrival / 2, y0 + 0.33, "Pulse arrival time (PAT)", ha="center", fontsize=10, fontweight="bold", color=INK)
    ax[1].annotate("", xy=(pep, y0), xytext=(0, y0), arrowprops=dict(arrowstyle="<|-|>", color=FIN, lw=1.3))
    ax[1].annotate("", xy=(arrival, y0), xytext=(pep, y0), arrowprops=dict(arrowstyle="<|-|>", color=MUTED, lw=1.3))
    ax[1].text(pep / 2, y0 + 0.05, "PEP", ha="center", fontsize=9, color=FIN, fontweight="bold")
    ax[1].text((pep + arrival) / 2, y0 + 0.05, "vascular transit (PTT) + sensor delay", ha="center", fontsize=8.5, color=MUTED)
    ax[1].set_ylim(-0.05, 1.08); ax[1].set_xlabel("Time after R-peak (ms)")
    fig.suptitle("PAT = pre-ejection period + pulse transit time (+ fixed sensor delay)", fontsize=11.5, fontweight="bold", x=0.5, y=0.99)
    fig.text(0.5, -0.02, "Schematic with idealised waveforms, not recorded data. PEP changes with contractility and heart rate, "
             "so PAT is not a pure arterial-stiffness measure.", ha="center", fontsize=8, color=MUTED)
    fig.savefig(OUT / "pat_schematic.png", dpi=170, bbox_inches="tight", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    overview(); pat_schematic(); print(sorted(p.name for p in OUT.glob("*.png")))
