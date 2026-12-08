# Documentation index

| Path | What it is |
|---|---|
| `protocols/protocol_exp01_exp02_v1.md` | Analysis protocol for Experiments 1 and 2, frozen in git **before** any analysis: hypotheses, endpoints, windows, quality rules, statistics. |
| `protocols/decision_log_exp01_exp02.md` | Dated log of every decision and deviation after the freeze (Experiments 1 and 2). |
| `protocols/dataset_audit_exp01_exp02.md` | Dataset audit: sources, verified sensor sites, sample sizes, feasibility checks, leakage risks. |
| `references/literature_matrix.csv` | The 12 verified sources used for background and gap statements. |
| `references/dataset_manifest.json` | Machine-readable dataset and prior-work manifest. |
| `verification_exp01_exp02.csv` | Output of `scripts/verify_results.py` (independent recomputation for Experiments 1 and 2). |
| `figures/` | Overview diagram and PAT schematic used in the top-level README (`scripts/make_overview_figures.py`). |
| `cv_summary.md` | Short project descriptions. |

Experiment 3 keeps its own frozen protocol and decision log in `experiments/03_earlobe_pat_bp_tracking/protocol/`.

**Numbering note.** The Experiment 1–2 protocol was written for a three-dataset portfolio:

| In the protocol | In this repository |
|---|---|
| Study 1 (Auricle) | Experiment 1 |
| Study 3 (WF-PPG) | Experiment 2 |
| Study 2 (PTT-PPG contact load) | Not included |

The decision log's references to `results/study2_ptt/` belong to that excluded study.
