#!/usr/bin/env python3
"""Simulation check of the set-valued Sepsis-3 call (sepsis_test.py).

Takes the 83 observed acute SOFA profiles and which components had outpatient records,
draws a hidden true baseline for each stay, and scores three rules against the true call
(true rise >= 2): baseline 0, the RSR set under assumption M, and the RSR set when M is broken.

Scenarios
  M holds:    each component is chronically raised with probability p; if raised, its baseline is
              uniform on 1..acute score (capped: resp <= 2, cv <= 1). Records show the true score.
  M broken:   as above, but with probability q a component's baseline is one point ABOVE its acute
              score (organ function better in the ICU window than at home, e.g. after transfusion).
  noisy rec.: M holds, but a record shows the true score +/- 1 (clipped to 0..4) and the interval
              used is [record - 1, record + 1]; the true score is always inside it.
Usage: python3 sepsis_simulation.py PER_STAY_CSV OUT_CSV
"""
import sys
import numpy as np, pandas as pd

COMP = ["resp", "coag", "liver", "cv", "cns", "renal"]; REC = ["renal", "coag", "liver", "cv"]
CAP = {"resp": 2, "cv": 1}
S = pd.read_csv(sys.argv[1]); a = S[COMP].fillna(0).to_numpy(int); has = np.stack(
    [(S[k + "_n"] > 0).to_numpy() if k in REC else np.zeros(len(S), bool) for k in COMP], 1)
capv = np.array([CAP.get(k, 4) for k in COMP])

def one(rng, p, q=0.0, noisy=False):
    n, K = a.shape
    raised = rng.random((n, K)) < p
    hi = np.minimum(a, capv)
    b = np.where(raised & (hi >= 1), rng.integers(1, np.maximum(hi, 1) + 1), 0)
    above = (rng.random((n, K)) < q) & (a < capv)
    b = np.where(above, a + 1, b)                                  # breaks M
    truth = (a.sum(1) - b.sum(1)) >= 2
    if noisy:
        r = np.clip(b + rng.integers(-1, 2, b.shape), 0, 4); L, U = np.clip(r - 1, 0, 4), np.clip(r + 1, 0, 4)
        L = np.minimum(L, b); U = np.maximum(U, b)                 # interval always holds the truth
    else:
        L = U = b
    lo = np.where(has, L, 0); up = np.where(has, U, np.minimum(a, capv))   # unrecorded: [0, min(acute, cap)]
    dlo, dhi = a.sum(1) - up.sum(1), a.sum(1) - lo.sum(1)
    call = np.where(dlo >= 2, 1, np.where(dhi < 2, 0, -1))
    det = call >= 0
    zero = a.sum(1) >= 2
    return dict(true_sepsis_pct=100 * truth.mean(), baseline0_false_pos_pct=100 * (zero & ~truth).mean(),
                baseline0_false_neg_pct=100 * (~zero & truth).mean(),
                rsr_undetermined_pct=100 * (~det).mean(),
                rsr_wrong_among_determined_pct=100 * (call[det] != truth[det]).mean() if det.any() else np.nan,
                truth_inside_rsr_interval_pct=100 * ((a.sum(1) - b.sum(1) >= dlo) & (a.sum(1) - b.sum(1) <= dhi)).mean())

rows = []
rng = np.random.default_rng(20261226)
for scen, kw in [("M holds", {}), ("noisy records", {"noisy": True}), ("M broken, q=0.05", {"q": 0.05}),
                 ("M broken, q=0.15", {"q": 0.15})]:
    for p in [0.1, 0.3, 0.5]:
        R = pd.DataFrame([one(rng, p, **kw) for _ in range(500)])
        rows.append(dict(scenario=scen, p_chronic=p, replicates=500, **R.mean().round(2).to_dict()))
T = pd.DataFrame(rows); T.to_csv(sys.argv[2], index=False); print(T.to_string(index=False))
