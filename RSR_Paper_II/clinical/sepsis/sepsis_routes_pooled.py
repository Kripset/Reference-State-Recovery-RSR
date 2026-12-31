"""Sepsis-3 with unknown baseline SOFA: RSR routes alone and pooled (Paper 1 v2.1.0, Section 8).

Usage: python3 sepsis_routes_pooled.py MEDS_DIR OUT_DIR
Needs sepsis_test.py in this folder (it loads the MIMIC-IV demo MEDS data and builds the
83 suspected-infection ICU stays).

Per SOFA component the baseline psi is estimated by
  Route 1: discharge (labs, last 48 h) or ICU-exit (MAP, GCS, PaO2/FiO2, last 24 h) value
  Route 2: other demo patients (leave one patient out): (a) mean offset discharge - outpatient,
           (b) regression of outpatient value on age, sex, CKD / cirrhosis codes (prior)
  Route 3: the patient's outpatient records 7-365 days before admission, plus outpatient limits
           (no ventilation: resp <= 2; no vasopressors: cv <= 1)
and the routes are pooled by inverse variance (Lemma 8.1). Components with no route data fall back to
[0, acute score] (assumption M).
"""
import sys, os
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import norm, chi2

HERE = Path(__file__).resolve().parent
MEDS, OUTD = sys.argv[1], sys.argv[2]
os.makedirs(OUTD, exist_ok=True)
sys.argv = ["sepsis_test.py", MEDS, OUTD]
g0 = {"__name__": "lib"}
exec(open(HERE / "sepsis_test.py").read(), g0)
globals().update({k: v for k, v in g0.items() if not k.startswith("__")})
S = build()

dx = df[c.str.startswith("DIAGNOSIS//")][["subject_id", "time", "hadm_id", "code"]]
LAB = {"renal": cre, "coag": plt_, "liver": bil}

def med_in(t, s, t0, t1, f=lambda v: v):
    x = t[(t.subject_id == s) & (t.time >= t0) & (t.time <= t1)].numeric_value
    return np.median(f(x.values.astype(float))) if len(x) else np.nan

def pf_last(s, t0, t1):
    pw = po2[(po2.subject_id == s) & (po2.time >= t0) & (po2.time <= t1)]; fw = fio2[fio2.subject_id == s]; v = []
    for _, q in pw.iterrows():
        f = fw[(fw.time <= q.time) & (fw.time >= q.time - 4 * H)]
        v.append(np.log(q.numeric_value / ((f.f.iloc[-1] if len(f) else 21.) / 100)))
    return np.median(v) if v else np.nan

# ---------- per ICU stay (all 140): Route 1 readouts, Route 3 records ----------
ALL = I.copy().reset_index(drop=True); rows = []
for _, r in ALL.iterrows():
    s = r.subject_id; d = {}
    for k, t in LAB.items(): d["y1_" + k] = med_in(t, s, r.disch - 48 * H, r.disch, np.log)
    d["y1_cv"] = med_in(mapv, s, r.icu_out - 24 * H, r.icu_out)
    gg = g[(g.subject_id == s) & (g.time >= r.icu_out - 24 * H) & (g.time <= r.icu_out)].gcs
    d["y1_cns"] = np.median(gg) if len(gg) else np.nan
    d["y1_resp"] = pf_last(s, r.icu_out - 24 * H, r.icu_out)
    for k in REC:
        x = OUTREC[k][(OUTREC[k].subject_id == s) & (OUTREC[k].time <= r.admit - 7 * D) & (OUTREC[k].time >= r.admit - 365 * D)].numeric_value.values.astype(float)
        x = np.log(x) if k != "cv" else x
        d["n3_" + k] = len(x); d["y3_" + k] = x.mean() if len(x) else np.nan
    rows.append(d)
ALL = pd.concat([ALL, pd.DataFrame(rows)], axis=1)
birth = df[c == "MEDS_BIRTH"].groupby("subject_id").time.first()
sexs = df[c.str.startswith("GENDER//")].groupby("subject_id").code.first().str.endswith("F")
ALL["age"] = [(r.admit - birth[r.subject_id]).days / 365.25 for _, r in ALL.iterrows()]
ALL["female"] = ALL.subject_id.map(sexs).astype(float)
hc = dx.groupby("hadm_id").code.apply(lambda s: " ".join(s))
ALL["ckd"] = ALL.hadm_id.map(hc).fillna("").str.contains(r"ICD//10//N18|ICD//9//585|ICD//10//Z992|ICD//9//V451")
ALL["cirr"] = ALL.hadm_id.map(hc).fillna("").str.contains(r"ICD//10//K70[34]|ICD//10//K74[66]|ICD//9//571[25]")
s3 = {}   # within-person SD of outpatient records (Route 3 noise)
for k in REC:
    t = OUTREC[k].copy(); t["v"] = np.log(t.numeric_value.astype(float)) if k != "cv" else t.numeric_value.astype(float)
    gsd = t.groupby("subject_id").v.agg(["var", "size"]); gsd = gsd[gsd["size"] >= 2]
    s3[k] = float(np.sqrt((gsd["var"] * (gsd["size"] - 1)).sum() / (gsd["size"] - 1).sum()))

# ---------- routes ----------
Z = norm.ppf(1 - 0.05 / (2 * 4))   # Bonferroni over 4 continuous components (Prop S.7b)
B = {"renal": np.log(1.5), "coag": np.log(1.5), "liver": np.log(2.0), "cv": 15.0}   # Cor 8.10 judgement bounds (my picks)
EXITF = {"renal": lambda v: sc_cre(np.exp(v)), "coag": lambda v: sc_plt(np.exp(v)), "liver": lambda v: sc_bil(np.exp(v)),
         "cv": lambda m: 1 if m < 70 else 0, "cns": lambda x: sc_gcs(x),
         "resp": lambda lpf: (2 if np.exp(lpf) < 300 else 1 if np.exp(lpf) < 400 else 0)}
CAP = {"resp": 2, "cv": 1}

def to_score(k, lo, hi, m):
    f = EXITF[k]
    if k == "coag": return f(hi), f(lo), f(m)
    if k == "cv": return (1 if hi < 70 else 0), (1 if lo < 70 else 0), (1 if m < 70 else 0)
    return f(lo), f(hi), f(m)

J = S.merge(ALL[["icustay_id"] + ["y1_" + k for k in COMP] + [p + k for k in REC for p in ["y3_", "n3_"]] +
                ["age", "female", "ckd", "cirr"]], on="icustay_id", how="left")
PAIR = {k: ALL[ALL["y1_" + k].notna() & (ALL["n3_" + k] > 0)].assign(off=lambda d: d["y1_" + k] - d["y3_" + k])[["subject_id", "off"]] for k in REC}
KC = {k: ALL[ALL["n3_" + k] > 0].groupby("subject_id").agg(y=("y3_" + k, "mean"), age=("age", "mean"), female=("female", "first"),
                                                           ckd=("ckd", "max"), cirr=("cirr", "max")).reset_index() for k in REC}

def kreg(k, r):
    d = KC[k][KC[k].subject_id != r.subject_id]
    cols = ["age", "female"] + (["ckd"] if k == "renal" else []) + (["cirr"] if k == "liver" else [])
    if len(d) < 15: cols = []
    X = np.column_stack([np.ones(len(d))] + [d[cc].astype(float).values for cc in cols]); y = d.y.values
    beta, *_ = np.linalg.lstsq(X, y, rcond=None); res = y - X @ beta; s2 = res @ res / max(len(y) - X.shape[1], 1)
    x0 = np.array([1.] + [float(r[cc]) for cc in cols])
    return float(x0 @ beta), float(s2 * (1 + x0 @ np.linalg.pinv(X.T @ X) @ x0))

def cohort_off(k, r):
    d = PAIR[k][PAIR[k].subject_id != r.subject_id].off.values
    return d.mean(), d.var(ddof=1), len(d)

def wcomb(ests):
    ests = [e for e in ests if e is not None]
    if not ests: return None
    w = np.array([1 / v for _, v in ests]); m = np.array([m for m, _ in ests])
    return float((w * m).sum() / w.sum()), float(1 / w.sum())

VARS = ["R1_cor810", "R1_onesided", "R2_kreg", "R3", "R1+R2", "R1+R3", "R2+R3", "pooled_strict", "pooled_prior"]
out = []
for i, r in J.iterrows():
    rec = {"subject_id": r.subject_id, "icustay_id": r.icustay_id, "acute_sofa": r.acute_sofa, "has_record": r.has_record,
           "call_baseline0": r.call_baseline0, "call_prior": r.call_prior}
    tot = {v: [0, 0] for v in VARS + ["M"]}
    for k in COMP:
        ak = 0 if pd.isna(r[k]) else int(r[k]); capk = min(ak, CAP.get(k, 4)); y1 = r["y1_" + k]; ests = {}
        if k in REC:
            e1 = e3 = None
            if pd.notna(y1): cm, cvv, m = cohort_off(k, r); e1 = (y1 - cm, cvv * (1 + 1 / m))
            if r[k + "_n"] > 0: e3 = (r["y3_" + k], s3[k] ** 2 / r[k + "_n"])
            ep = kreg(k, r)
            ests = {"R2_kreg": ep, "R3": e3, "R1+R2": e1, "R1+R3": e3, "R2+R3": wcomb([ep, e3]) if e3 else None,
                    "pooled_strict": wcomb([e1, e3]), "pooled_prior": wcomb([e1, e3, ep])}
        for v in VARS:
            if v == "R1_cor810": iv = to_score(k, y1 - B[k], y1 + B[k], y1) if (k in REC and pd.notna(y1)) else None
            elif v == "R1_onesided": iv = (0, EXITF[k](y1), 0) if pd.notna(y1) else None
            else:
                e = ests.get(v); iv = None if e is None else to_score(k, e[0] - Z * np.sqrt(e[1]), e[0] + Z * np.sqrt(e[1]), e[0])
            if iv is None: lo, hi = 0, capk
            else:
                lo, hi, _ = iv; hi = min(hi, CAP.get(k, 4)); lo = min(lo, hi)
                if lo <= ak: hi = min(hi, ak)    # assumption M, unless the route's interval lies wholly above the acute score
            tot[v][0] += lo; tot[v][1] += hi
        tot["M"][1] += capk
    for v in VARS + ["M"]:
        lo, hi = tot[v]; dlo, dhi = r.acute_sofa - hi, r.acute_sofa - lo
        rec["call_" + v] = "sepsis" if dlo >= 2 else "not sepsis" if dhi < 2 else "undetermined"
        rec["blo_" + v], rec["bhi_" + v] = lo, hi
    out.append(rec)
O = pd.DataFrame(out)
O.to_csv(f"{OUTD}/routes_per_stay.csv", index=False)
summ = []
for v in ["M"] + VARS:
    vc = O["call_" + v].value_counts(); h = O[O.has_record]; det = h[h["call_" + v] != "undetermined"]
    summ.append({"variant": v, "sepsis": vc.get("sepsis", 0), "undetermined": vc.get("undetermined", 0), "not": vc.get("not sepsis", 0),
                 "rec_det": len(det), "rec_det_wrong": int((det["call_" + v] != det.call_prior).sum())})
print(pd.DataFrame(summ).to_string(index=False))
