"""Write ca125_sensitivity.csv and ca125_specificity.csv (Paper II, CA-125 table) from sim_ca125.py.

Usage: python ca125_tables.py [OUT_DIR]   (default: this folder's tables_rerun/)

Design (as in REPORT.md, section 2):
  annual x7       seed 20261226, four populations
  every 3 months  seed 20261227, 12 screens, reference and African populations
  annual: 100,000 healthy women and 20,000 cancers per population; quarterly: 50,000 and 10,000.
  Checked 31 Dec 2026: with these defaults both CSVs match the delivered ones exactly.
  Every rule's threshold is set per screen to 1% false alarms in the reference healthy
  women and applied unchanged to the other populations.
  A cancer counts if its first screen comes before clinical diagnosis; it is detected
  if any available screen alarms; lead time = diagnosis time minus first alarm time.
"""
import os, sys
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sim_ca125 as S

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "tables_rerun")
os.makedirs(OUT, exist_ok=True)
N_H, N_C = 100_000, 20_000
RULES = ["ST", "PEB", "OWN", "ROCA"]
STRATA = [("all", None), ("no screen before change (baseline not identified)", 0),
          ("1 screen before change", 1), ("2 screens before change", 2), ("3+ screens before change", 3)]
SIZES = {"annual x7": (N_H, N_C), "every 3 months x12": (50_000, 10_000)}
SCHEDULES = [("annual x7", np.arange(7.0), 20261226, list(S.SHIFTS)),
             ("every 3 months x12", np.arange(12) * 0.25, 20261227, ["reference", "African (Pauler 2001)"])]


def scores(y):
    K = y.shape[1]
    st = (y - S.M) / np.sqrt(S.SB**2 + S.SX**2)
    return {"ST": st, "PEB": S.peb_z(y, prior=True), "OWN": S.peb_z(y, prior=False),
            "ROCA": S.roca_bf(y, chunk=3000)}


sens_rows, spec_rows = [], []
for sched, times, seed, groups in SCHEDULES:
    S.TIMES = times
    rng = np.random.default_rng(seed)
    nh, nc = SIZES[sched]
    data = {g: S.simulate(rng, nh, nc, S.SHIFTS[g]) for g in groups}
    thr = None
    for g in groups:
        yh, c = data[g]
        sh, sc = scores(yh), scores(c["y"])
        if thr is None:  # reference population comes first
            thr = {r: np.nanquantile(sh[r], 0.99, axis=0) for r in RULES}
        elig = ~np.isnan(c["y"][:, 0])
        for r in RULES:
            hit_h = sh[r] > thr[r][None, :]
            fpr = hit_h.mean(0)
            spec_rows.append(dict(schedule=sched, group=g, rule=r, fpr_first_screen=round(fpr[0], 4),
                                  fpr_second=round(fpr[1], 4), fpr_last=round(fpr[-1], 4),
                                  women_with_any_false_alarm=round(hit_h.any(1).mean(), 4)))
            hit_c = np.nan_to_num(sc[r], nan=-np.inf) > thr[r][None, :]
            det = hit_c.any(1)
            t_alarm = np.where(det, times[hit_c.argmax(1)], np.nan)
            lead = c["dx"] - t_alarm
            for name, k in STRATA:
                m = elig.copy()
                if k is not None:
                    m &= (c["npre"] >= 3) if k == 3 else (c["npre"] == k)
                sens_rows.append(dict(schedule=sched, group=g, rule=r, stratum=name, n_cases=int(m.sum()),
                                      sensitivity=round(det[m].mean(), 4),
                                      mean_lead_years=round(np.nanmean(lead[m & det]), 4)))

pd.DataFrame(sens_rows).to_csv(os.path.join(OUT, "ca125_sensitivity.csv"), index=False)
pd.DataFrame(spec_rows).to_csv(os.path.join(OUT, "ca125_specificity.csv"), index=False)
print("wrote", OUT)
