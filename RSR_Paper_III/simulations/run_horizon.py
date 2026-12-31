"""Reconstruction horizon note, Figures 1 and 3 and the horizon numbers in Section 4.

The horizon experiment shares one seeded random stream with three earlier
checks in experiments2.py, so they are run first (their results are discarded)
to reproduce the published numbers exactly.
Usage: python run_horizon.py [OUT_DIR]   (default: out)
"""
import os, sys, json
OUT = sys.argv[1] if len(sys.argv) > 1 else "out"
os.makedirs(OUT, exist_ok=True)
sys.argv = [sys.argv[0], OUT]
import experiments2 as X
X.experiment_threshold(); X.experiment_wearable(); X.experiment_dose()
X.experiment_horizon()
res = {k: X.R2[k] for k in ("horizon_sim", "horizon_est")}
json.dump(res, open(os.path.join(OUT, "horizon_results.json"), "w"), indent=2)
print(json.dumps(res["horizon_sim"]["laws"], indent=1))
print("cohort horizon:", res["horizon_est"]["s_true"], res["horizon_est"]["ci90"])
