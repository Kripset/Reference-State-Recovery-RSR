#!/usr/bin/env python3
"""Sepsis-3 with an unknown baseline SOFA: three calls per ICU stay on the open MIMIC-IV demo (MEDS 0.0.1).

Calls per suspected-infection ICU stay:
  1. Sepsis-3 convention: unknown baseline SOFA = 0, sepsis if acute SOFA >= 2.
  2. Prior baseline: outpatient records 7-365 d before admission fix the renal, coagulation,
     liver and cardiovascular components (median record); the rest stay at 0.
  3. RSR set-valued call: each component's baseline lies in an interval; the call is
     sepsis if every admissible baseline gives a rise >= 2, not sepsis if none does,
     otherwise undetermined.

Usage: python3 sepsis_test.py MEDS_DIR OUT_DIR
MEDS_DIR holds data/{train,tuning,held_out}/0.parquet and metadata/codes.parquet from
https://physionet-open.s3.amazonaws.com/mimic-iv-demo-meds/0.0.1/ (no credentials needed).
Needs pandas, numpy, pyarrow.
"""
import os, sys
import numpy as np, pandas as pd

MEDS, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
H = pd.Timedelta(hours=1); D = pd.Timedelta(days=1)

df = pd.concat([pd.read_parquet(f"{MEDS}/data/{s}/0.parquet") for s in ["train", "tuning", "held_out"]])
df["code"] = df.code.astype(str); c = df.code

# ---------------- admissions, ICU stays ----------------
adm = df[c.str.startswith("HOSPITAL_ADMISSION")][["subject_id", "time", "hadm_id"]].rename(columns={"time": "admit"})
dis = df[c.str.startswith("HOSPITAL_DISCHARGE")][["subject_id", "time", "hadm_id"]].rename(columns={"time": "disch"})
A = adm.merge(dis, on=["subject_id", "hadm_id"]).dropna(subset=["hadm_id"])
ia = df[c.str.startswith("ICU_ADMISSION")][["subject_id", "time", "icustay_id", "hadm_id"]].rename(columns={"time": "icu_in"})
io = df[c.str.startswith("ICU_DISCHARGE")][["icustay_id", "time"]].rename(columns={"time": "icu_out"})
I = ia.merge(io, on="icustay_id").merge(A[["hadm_id", "admit", "disch"]], on="hadm_id", how="left")

# ---------------- suspected infection: first systemic antibacterial ----------------
# The demo in MEDS form has no microbiology table, so cultures cannot be paired with antibiotics
# (Seymour 2016). Suspected infection = first systemic antibacterial from 24 h before ICU admission
# to ICU discharge; cefazolin excluded (mostly surgical prophylaxis). Sensitivity variants below.
ANTIBAC = ["vancomycin", "piperacillin", "cefepime", "ceftriaxone", "meropenem", "levofloxacin", "ciprofloxacin",
           "metronidazole", "ampicillin", "azithromycin", "cefazolin", "linezolid", "daptomycin", "aztreonam",
           "gentamicin", "tobramycin", "sulfameth", "clindamycin", "doxycycline", "nafcillin", "ceftazidime",
           "cefpodoxime", "amoxicillin", "cefuroxime", "ertapenem", "imipenem", "moxifloxacin", "cephalexin",
           "erythromycin", "nitrofurantoin"]
med = df[c.str.startswith("MEDICATION//")].copy()
p = med.code.str.split("//"); med["drug"] = p.str[1].str.lower(); med["act"] = p.str[2]
emar = med[med.drug.str.contains("|".join(ANTIBAC)) & ~med.drug.str.contains("ophth|neomycin|otic|cream|ointment")
           & med.act.str.contains("Administered")][["subject_id", "time", "hadm_id", "drug"]]
ABX_ITEMS = {"225902": "tobramycin", "225855": "ceftriaxone", "225892": "piperacillin", "225879": "levofloxacin",
             "225853": "ceftazidime", "225859": "ciprofloxacin", "225847": "aztreonam", "225798": "vancomycin",
             "225843": "ampicillin-sulbactam", "225883": "meropenem", "225865": "doxycycline", "225899": "tmp-smx",
             "225866": "erythromycin", "225893": "piperacillin-tazobactam", "225842": "ampicillin",
             "225850": "cefazolin", "225860": "clindamycin", "225884": "metronidazole", "225851": "cefepime",
             "225845": "azithromycin"}
icu_ab = df[c.isin(["INFUSION_START//" + k for k in ABX_ITEMS])][["subject_id", "time", "hadm_id", "code"]].copy()
icu_ab["drug"] = icu_ab.code.str.split("//").str[1].map(ABX_ITEMS); icu_ab = icu_ab.drop(columns="code")
AB = pd.concat([emar, icu_ab]).sort_values("time")

def first_abx(r, exclude_cefazolin=True, min_days=1):
    a = AB[(AB.subject_id == r.subject_id) & (AB.time >= r.icu_in - 24 * H) & (AB.time <= r.icu_out)]
    if exclude_cefazolin: a = a[~a.drug.str.contains("cefazolin")]
    if len(a) == 0: return pd.NaT
    if min_days > 1 and a[a.time < a.time.iloc[0] + 4 * D].time.dt.normalize().nunique() < min_days: return pd.NaT
    return a.time.iloc[0]
I["t_inf"] = I.apply(first_abx, axis=1)
I["t_inf_2d"] = I.apply(lambda r: first_abx(r, True, 2), axis=1)
I["t_inf_any"] = I.apply(lambda r: first_abx(r, False, 1), axis=1)

# ---------------- SOFA inputs ----------------
def get(code):
    return df[c == code][["subject_id", "time", "hadm_id", "numeric_value", "text_value"]].dropna(subset=["numeric_value"])
cre = get("LAB//50912//mg/dL"); plt_ = get("LAB//51265//K/uL"); bil = get("LAB//50885//mg/dL")
po2 = get("LAB//50821//mm Hg")
spec = df[c == "LAB//52033//UNK"][["subject_id", "time", "text_value"]].rename(columns={"text_value": "spec"})
po2 = po2.merge(spec, on=["subject_id", "time"], how="left"); po2 = po2[po2.spec == "ART."]      # arterial only
fio2 = pd.concat([get("LAB//223835//UNK"), get("LAB//50816//%")])
fio2["f"] = np.where(fio2.numeric_value <= 1, fio2.numeric_value * 100, fio2.numeric_value)
fio2 = fio2[(fio2.f >= 21) & (fio2.f <= 100)]
dev = df[c == "LAB//226732//UNK"][["subject_id", "time", "text_value"]]
vent = pd.concat([df[c == "LAB//223849//UNK"][["subject_id", "time"]],
                  dev[dev.text_value.isin(["Endotracheal tube", "Tracheostomy tube"])][["subject_id", "time"]]])
mapv = pd.concat([get("LAB//220052//mmHg"), get("LAB//220181//mmHg"), get("LAB//225312//mmHg")])
mapv = mapv[(mapv.numeric_value > 10) & (mapv.numeric_value < 200)]
gE, gV, gM = [df[c == k][["subject_id", "time", "numeric_value", "text_value"]]
              for k in ["LAB//220739//UNK", "LAB//223900//UNK", "LAB//223901//UNK"]]
g = (gE.rename(columns={"numeric_value": "e"})[["subject_id", "time", "e"]]
     .merge(gV.rename(columns={"numeric_value": "v", "text_value": "vt"})[["subject_id", "time", "v", "vt"]], on=["subject_id", "time"])
     .merge(gM.rename(columns={"numeric_value": "m"})[["subject_id", "time", "m"]], on=["subject_id", "time"]))
g["gcs"] = np.where(g.vt == "No Response-ETT", 15, g.e + g.v + g.m)   # mimic-code convention: intubated -> 15
PRES = {"221906": "ne", "221289": "epi", "221662": "dopa", "221653": "dobu"}
vs = df[c.isin(["INFUSION_START//" + k for k in PRES])][["subject_id", "time", "code", "numeric_value", "unit", "order_id"]].copy()
ve = df[c.isin(["INFUSION_END//" + k for k in PRES])][["time", "code", "order_id"]].copy()
vs["drug"] = vs.code.str.split("//").str[1].map(PRES); ve["drug"] = ve.code.str.split("//").str[1].map(PRES)
VP = vs.merge(ve.rename(columns={"time": "tend"}).drop(columns="code"), on=["order_id", "drug"], how="left")

def sc_cre(x): return 0 if x < 1.2 else 1 if x < 2 else 2 if x < 3.5 else 3 if x < 5 else 4
def sc_plt(x): return 0 if x >= 150 else 1 if x >= 100 else 2 if x >= 50 else 3 if x >= 20 else 4
def sc_bil(x): return 0 if x < 1.2 else 1 if x < 2 else 2 if x < 6 else 3 if x < 12 else 4
def sc_gcs(x): return 0 if x >= 15 else 1 if x >= 13 else 2 if x >= 10 else 3 if x >= 6 else 4
def win(t, s, lo, hi): return t[(t.subject_id == s) & (t.time >= lo) & (t.time <= hi)]
COMP = ["resp", "coag", "liver", "cv", "cns", "renal"]

def acute(r):
    """Worst score of each SOFA component from 48 h before to 24 h after suspected infection.
    Renal from creatinine only (urine output not used)."""
    lo, hi = r.t_inf - 48 * H, r.t_inf + 24 * H; s = r.subject_id; out = {}
    for k, t, f in [("renal", cre, sc_cre), ("coag", plt_, sc_plt), ("liver", bil, sc_bil)]:
        x = win(t, s, lo, hi).numeric_value; out[k] = max(map(f, x)) if len(x) else np.nan
    x = win(g, s, lo, hi).gcs; out["cns"] = max(map(sc_gcs, x)) if len(x) else np.nan
    fw = fio2[fio2.subject_id == s]; vw = vent[vent.subject_id == s]; rs = []
    for _, q in win(po2, s, lo, hi).iterrows():
        f = fw[(fw.time <= q.time) & (fw.time >= q.time - 4 * H)]
        pf = q.numeric_value / ((f.f.iloc[-1] if len(f) else 21.0) / 100)
        onv = ((vw.time >= q.time - 6 * H) & (vw.time <= q.time + 6 * H)).any()
        rs.append(4 if (pf < 100 and onv) else 3 if (pf < 200 and onv) else 2 if pf < 300 else 1 if pf < 400 else 0)
    out["resp"] = max(rs) if rs else np.nan
    m = win(mapv, s, lo, hi).numeric_value
    cv = (1 if m.min() < 70 else 0) if len(m) else np.nan
    for _, q in VP[(VP.subject_id == s) & (VP.time <= hi) & (VP.tend.fillna(VP.time) >= lo)].iterrows():
        rate = q.numeric_value if q.unit == "mcg/kg/min" else np.nan; base = 0 if cv != cv else cv
        if q.drug in ("ne", "epi"): cv = max(base, 4 if (rate == rate and rate > 0.1) else 3)
        elif q.drug == "dopa": cv = max(base, 4 if rate > 15 else 3 if rate > 5 else 2)
        elif q.drug == "dobu": cv = max(base, 2)
    out["cv"] = cv
    return pd.Series(out)

# ---------------- Route 3 records: outpatient values before admission ----------------
def outside_admissions(t):
    t = t[t.hadm_id.isna()].copy(); keep = []
    for _, row in t.iterrows():
        a = A[A.subject_id == row.subject_id]
        keep.append(not ((a.admit <= row.time) & (row.time <= a.disch)).any())
    return t[np.array(keep, dtype=bool)]
OUTREC = {"renal": outside_admissions(cre), "coag": outside_admissions(plt_), "liver": outside_admissions(bil)}
bp = df[c == "Blood Pressure"][["subject_id", "time", "text_value"]].dropna()
sp = bp.text_value.str.split("/", expand=True).apply(pd.to_numeric, errors="coerce")
bp["numeric_value"] = (sp[0] + 2 * sp[1]) / 3; OUTREC["cv"] = bp.dropna(subset=["numeric_value"])   # outpatient MAP
SCF = {"renal": sc_cre, "coag": sc_plt, "liver": sc_bil, "cv": lambda m: 1 if m < 70 else 0}
REC = ["renal", "coag", "liver", "cv"]

def records(r, lo_d=365, hi_d=7):
    res = {}
    for k, t in OUTREC.items():
        x = t[(t.subject_id == r.subject_id) & (t.time <= r.admit - hi_d * D) & (t.time >= r.admit - lo_d * D)].numeric_value
        res[k + "_n"] = len(x)
        if len(x):
            scs = [SCF[k](v) for v in x]
            res[k + "_bmin"], res[k + "_bmax"], res[k + "_bmed"] = min(scs), max(scs), SCF[k](np.median(x))
    return pd.Series(res)

def bounds(r, mode="M"):
    """Interval for the total baseline SOFA.
    Recorded component: [lowest, highest] score among its records.
    Unrecorded component: [0, cap]; cap = the acute score under assumption M (baseline no worse than the
    worst acute value), or 4 with no assumption. Both modes also use two facts about outpatients:
    no mechanical ventilation (resp <= 2) and no vasopressors (cv <= 1)."""
    L = U = 0
    for k in COMP:
        ak = 0 if pd.isna(r[k]) else r[k]
        if k in REC and r.get(k + "_n", 0) > 0: lo, hi = r[k + "_bmin"], r[k + "_bmax"]
        else:
            lo, hi = 0, (ak if mode == "M" else 4)
            if k == "resp": hi = min(hi, 2)
            if k == "cv": hi = min(hi, 1)
        L += lo; U += hi
    return L, U

def calls(T, mode="M"):
    b = np.array([bounds(r, mode) for _, r in T.iterrows()])
    dlo, dhi = T.acute_sofa.values - b[:, 1], T.acute_sofa.values - b[:, 0]
    return dlo, dhi, np.where(dlo >= 2, "sepsis", np.where(dhi < 2, "not sepsis", "undetermined"))

def build(col="t_inf", lo_d=365, hi_d=7):
    T = I[I[col].notna()].copy().reset_index(drop=True); T["t_inf"] = T[col]
    T[COMP] = T.apply(acute, axis=1); T["acute_sofa"] = T[COMP].fillna(0).sum(axis=1)   # missing component = 0
    R = T.apply(lambda r: records(r, lo_d, hi_d), axis=1)
    T = pd.concat([T, R], axis=1)
    for k in REC:
        for s in ["_n", "_bmin", "_bmax", "_bmed"]:
            if k + s not in T: T[k + s] = 0 if s == "_n" else np.nan
    T["has_record"] = T[[k + "_n" for k in REC]].sum(axis=1) > 0
    T["call_baseline0"] = np.where(T.acute_sofa >= 2, "sepsis", "not sepsis")
    T["baseline_prior"] = sum(T[k + "_bmed"].fillna(0) for k in REC)
    T["call_prior"] = np.where(T.acute_sofa - T.baseline_prior >= 2, "sepsis", "not sepsis")
    for mode in ["M", "none"]:
        T["delta_lo_" + mode], T["delta_hi_" + mode], T["call_rsr_" + mode] = calls(T, mode)
    return T

if __name__ == "__main__":
    S = build()
    keep = ["subject_id", "hadm_id", "icustay_id", "acute_sofa"] + COMP + \
           [k + s for k in REC for s in ["_n", "_bmin", "_bmax", "_bmed"]] + \
           ["has_record", "baseline_prior", "call_baseline0", "call_prior",
            "delta_lo_M", "delta_hi_M", "call_rsr_M", "delta_lo_none", "delta_hi_none", "call_rsr_none"]
    # pseudonymous research ids from the open demo; times are shifted in MIMIC and left out here
    S[keep].to_csv(f"{OUT}/sepsis_per_stay.csv", index=False)
    rows = []
    for nm, col in [("primary: antibacterial, no cefazolin", "t_inf"), ("antibacterial on >=2 days", "t_inf_2d"),
                    ("any antibacterial incl. cefazolin", "t_inf_any")]:
        for lo_d, hi_d in [(365, 7), (730, 7), (365, 1)]:
            T = S if (col == "t_inf" and (lo_d, hi_d) == (365, 7)) else build(col, lo_d, hi_d)
            h = T[T.has_record]
            rows.append(dict(cohort=nm, record_window=f"{hi_d}-{lo_d} d before admission", stays=len(T),
                             subjects=T.subject_id.nunique(), sepsis_baseline0=int((T.call_baseline0 == "sepsis").sum()),
                             stays_with_record=len(h), flips_prior_vs_baseline0=int((h.call_prior != h.call_baseline0).sum()),
                             rsr_sepsis=int((T.call_rsr_M == "sepsis").sum()), rsr_not=int((T.call_rsr_M == "not sepsis").sum()),
                             rsr_undetermined=int((T.call_rsr_M == "undetermined").sum()),
                             rsr_undetermined_pct=round(100 * (T.call_rsr_M == "undetermined").mean(), 1),
                             rsr_noassump_undetermined=int((T.call_rsr_none == "undetermined").sum())))
    pd.DataFrame(rows).to_csv(f"{OUT}/sepsis_sensitivity.csv", index=False)
    print(pd.DataFrame(rows).to_string(index=False))
