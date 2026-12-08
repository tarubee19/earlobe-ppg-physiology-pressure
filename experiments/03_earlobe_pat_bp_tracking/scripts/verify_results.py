"""Independent recomputation of the primary Phase 2 estimates from results/phase1/windows.csv.gz with plain numpy
(no project modules): participant-demeaned (fixed-effects) within-person slopes and Holm order. Exit 1 on mismatch."""
import json, sys
import numpy as np, pandas as pd

W = pd.read_csv("results/phase1/windows.csv.gz"); P = pd.read_csv("results/phase2/primary_within_between.csv")
rows, ok_all = [], True
for site in ("ear", "fin", "diff"):
    d = W[W[f"n_valid_{site}"] >= 20]
    for y in ("sbp", "dbp"):
        q = d[["subject", f"B_{site}", y]].dropna()
        x = q[f"B_{site}"] / 10.0; yy = q[y]
        xd = x - x.groupby(q.subject).transform("mean"); yd = yy - yy.groupby(q.subject).transform("mean")
        b = float((xd * yd).sum() / (xd ** 2).sum())
        ref = P[(P.site == site) & (P.y == y)].iloc[0]
        ok = abs(b - ref.fe_slope) < 1e-6 and int(len(q)) == int(ref.n_win)
        ok_all &= ok
        rows.append(dict(check=f"{site}-{y} FE slope", recomputed=round(b, 4), reported=round(ref.fe_slope, 4), n=len(q), ok=ok))
# Holm by hand
p = P.within_p.to_numpy(); o = np.argsort(p); m = len(p); adj = np.empty(m); run = 0
for k, i in enumerate(o):
    run = max(run, min(1, (m - k) * p[i])); adj[i] = run
ok = np.allclose(adj, P.p_holm.to_numpy()); ok_all &= ok
rows.append(dict(check="Holm adjustment", recomputed="", reported="", n=m, ok=ok))
# participant counts and no beat-level units
ok = bool((P.n_part == W.subject.nunique()).all()); ok_all &= ok
rows.append(dict(check="all 40 participants in every primary model", recomputed=int(P.n_part.min()), reported=int(W.subject.nunique()), n="", ok=ok))
R = pd.DataFrame(rows); R.to_csv("results/verification.csv", index=False); print(R.to_string(index=False))
sys.exit(0 if ok_all else 1)
