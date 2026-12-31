#!/usr/bin/env python3
"""Figure 3 of Paper II: Sepsis-3 calls for the 83 stays under each route variant.
Usage: python3 figure3_sepsis_routes.py ROUTES_SUMMARY_CSV OUT_PNG
ROUTES_SUMMARY_CSV is routes_summary.csv written by sepsis_summary_tables.py."""
import sys
import pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

S = pd.read_csv(sys.argv[1]).set_index("variant")
labels = [("M", "No route (assumption M only)"), ("R1_cor810", "Route 1 alone, bias bound (Cor 8.10)"),
          ("R1_onesided", "Route 1 one-sided (exit \u2265 baseline)"), ("R2_kreg", "Route 2 alone, cohort regression [prior]"),
          ("R1+R2", "Routes 1+2, calibrated offset"), ("R3", "Route 3 alone, records"), ("R1+R3", "Routes 1+3"),
          ("R2+R3", "Routes 2+3 [prior]"), ("pooled_strict", "Pooled 1+2+3, data only"),
          ("pooled_prior", "Pooled 1+2+3 + cohort regression [prior]")]
B0_SEPSIS = 75   # sepsis calls with a baseline of 0 (sepsis_per_stay.csv)
fig, ax = plt.subplots(figsize=(10, 5.5))
for i, (k, lab) in enumerate(labels):
    s, u, n = S.loc[k, ["sepsis", "undetermined", "not"]]
    y = len(labels) - 1 - i
    ax.barh(y, s, color="#2060a8")
    ax.barh(y, u, left=s, color="#c8c8c8", hatch="//", edgecolor="white")
    ax.barh(y, n, left=s + u, color="#e08a2e")
    ax.text(s / 2, y, str(s), color="white", ha="center", va="center")
ax.set_yticks(range(len(labels))); ax.set_yticklabels([l for _, l in labels][::-1])
ax.axvline(B0_SEPSIS, color="k", ls=":")
total = int(S.loc["M", ["sepsis", "undetermined", "not"]].sum())
ax.set_xlim(0, total); ax.set_xlabel(f"ICU stays with suspected infection (n = {total})")
ax.set_title(f"Sepsis-3 call by recovery route; baseline 0 calls {B0_SEPSIS} sepsis (dotted)")
for sp in ("top", "right"): ax.spines[sp].set_visible(False)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color="#2060a8", label="sepsis"), Patch(facecolor="#c8c8c8", hatch="//", edgecolor="white", label="undetermined"),
                   Patch(color="#e08a2e", label="not sepsis")], loc="upper center", bbox_to_anchor=(0.4, -0.13), ncol=3, frameon=False)
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=200)
