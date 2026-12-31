"""Write the three sepsis summary tables behind Paper II Tables 4 and S9.

Usage: python sepsis_summary_tables.py MEDS_DIR OUT_DIR
Runs sepsis_routes_pooled.py (same folder) in-process, which writes routes_per_stay.csv, then writes
  routes_summary.csv          calls per route variant, flips of baseline-0 sepsis calls, record-stay checks
  component_coverage.csv      per SOFA component, how often a variant's baseline score interval holds the
                              record-based score (variants that do not use the records)
  qtest_and_error_vs_kreg.csv Cochran's Q between Routes 1+2a and Route 3 (Thm 8.4) and median absolute
                              error of each point estimate against the record mean
Definitions:
  record-based ("true") component score = score of the median outpatient record (_bmed), 0 if no record;
  a determined call is wrong if it differs from call_prior (the record-based call);
  point call: acute SOFA minus the sum of component point scores (0 where the variant has no estimate) >= 2.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
MEDS, OUTD = sys.argv[1], sys.argv[2]
ns = {"__name__": "routes", "__file__": str(HERE / "sepsis_routes_pooled.py")}
sys.argv = ["sepsis_routes_pooled.py", MEDS, OUTD]
exec(compile(open(HERE / "sepsis_routes_pooled.py").read(), "sepsis_routes_pooled.py", "exec"), ns)
J, O, COMP, REC = ns["J"], ns["O"], ns["COMP"], ns["REC"]
cohort_off, kreg, wcomb, to_score = ns["cohort_off"], ns["kreg"], ns["wcomb"], ns["to_score"]
s3, B, Z, EXITF, CAP = ns["s3"], ns["B"], ns["Z"], ns["EXITF"], ns["CAP"]

VARS = ["R1_cor810", "R1_onesided", "R2_kreg", "R3", "R1+R2", "R1+R3", "R2+R3", "pooled_strict", "pooled_prior"]
TIER = {"M": "assumption M only", "R1_cor810": "judgement bound", "R1_onesided": "assumption (exit no better than baseline)",
        "R2_kreg": "PRIOR", "R3": "STRICT", "R1+R2": "STRICT (cohort-calibrated)", "R1+R3": "STRICT", "R2+R3": "PRIOR",
        "pooled_strict": "STRICT (cohort-calibrated)", "pooled_prior": "PRIOR"}
USES_REC = {"R3", "R1+R3", "R2+R3", "pooled_strict", "pooled_prior"}

cov, qrows, err, point = [], [], [], {v: [] for v in VARS}
for _, r in J.iterrows():
    pts = {v: 0 for v in VARS}
    for k in COMP:
        ak = 0 if pd.isna(r[k]) else int(r[k]); y1 = r["y1_" + k]
        ests = {}; e1 = e3 = None
        if k in REC:
            if pd.notna(y1):
                cm, cvv, m = cohort_off(k, r); e1 = (y1 - cm, cvv * (1 + 1 / m))
            if r[k + "_n"] > 0: e3 = (r["y3_" + k], s3[k] ** 2 / r[k + "_n"])
            ep = kreg(k, r)
            ests = {"R2_kreg": ep, "R3": e3, "R1+R2": e1, "R1+R3": e3, "R2+R3": wcomb([ep, e3]) if e3 else None,
                    "pooled_strict": wcomb([e1, e3]), "pooled_prior": wcomb([e1, e3, ep])}
            if e1 is not None and e3 is not None:
                Q = (e1[0] - e3[0]) ** 2 / (e1[1] + e3[1])
                both = wcomb([e1, ep])
                err.append(dict(k=k, Q=Q, naive=abs(y1 - e3[0]), R1R2=abs(e1[0] - e3[0]), kreg=abs(ep[0] - e3[0]),
                                R1R2_kreg=abs(both[0] - e3[0])))
        truth = r[k + "_bmed"] if (k in REC and r[k + "_n"] > 0) else None
        for v in VARS:
            if v == "R1_cor810": iv = to_score(k, y1 - B[k], y1 + B[k], y1) if (k in REC and pd.notna(y1)) else None
            elif v == "R1_onesided": iv = (0, EXITF[k](y1), EXITF[k](y1)) if pd.notna(y1) else None
            else:
                e = ests.get(v); iv = None if e is None else to_score(k, e[0] - Z * np.sqrt(e[1]), e[0] + Z * np.sqrt(e[1]), e[0])
            if iv is None: continue
            lo, hi, mid = iv; hi = min(hi, CAP.get(k, 4)); lo = min(lo, hi)
            pts[v] += min(mid, hi)
            if truth is not None and v in ("R1_cor810", "R1_onesided", "R2_kreg", "R1+R2"):
                cov.append(dict(variant=v, comp=k, covered=lo <= truth <= hi, width=hi - lo))
    for v in VARS: point[v].append(pts[v])

summ = []
for v in ["M"] + VARS:
    c = O["call_" + v]; vc = c.value_counts(); h = O[O.has_record]; det = h[h["call_" + v] != "undetermined"]
    p = pd.Series(point[v] if v != "M" else [0] * len(J), index=J.index)   # M: no estimate anywhere, point 0
    if True:
        pc = np.where(J.acute_sofa - p >= 2, "sepsis", "not sepsis")
        pw = int((pc[O.has_record.values] != h.call_prior.values).sum())
    summ.append({"variant": v, "tier": TIER[v], "sepsis": vc.get("sepsis", 0), "undetermined": vc.get("undetermined", 0),
                 "not": vc.get("not sepsis", 0),
                 "b0_sepsis_to_not": int(((O.call_baseline0 == "sepsis") & (c == "not sepsis")).sum()),
                 "rec_det": len(det), "rec_det_wrong": int((det["call_" + v] != det.call_prior).sum()),
                 "rec_point_wrong": pw, "scored_vs_truth": "circular" if v in USES_REC else "yes"})
pd.DataFrame(summ).to_csv(f"{OUTD}/routes_summary.csv", index=False)

C = pd.DataFrame(cov)
C["vo"] = C.variant.map({v: i for i, v in enumerate(VARS)}); C["co"] = C.comp.map({k: i for i, k in enumerate(REC)})
C = C.sort_values(["vo", "co"], kind="stable").drop(columns=["vo", "co"])
C = C.groupby(["variant", "comp"], sort=False).agg(n=("covered", "size"), coverage=("covered", "mean"),
                                                   mean_width=("width", "mean")).reset_index()
C.to_csv(f"{OUTD}/component_coverage.csv", index=False)

E = pd.DataFrame(err)
E = E.groupby("k").agg(n=("Q", "size"), Q_reject_5pct=("Q", lambda q: int((q > chi2.ppf(0.95, 1)).sum())),
                       medAE_naive_discharge=("naive", "median"), medAE_R1R2=("R1R2", "median"),
                       medAE_kreg=("kreg", "median"), medAE_R1R2_plus_kreg=("R1R2_kreg", "median")).round(3).reset_index()
E.to_csv(f"{OUTD}/qtest_and_error_vs_kreg.csv", index=False)
print(pd.DataFrame(summ).to_string(index=False)); print(C.to_string(index=False)); print(E.to_string(index=False))
