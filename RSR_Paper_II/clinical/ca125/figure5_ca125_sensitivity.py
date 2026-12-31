#!/usr/bin/env python3
"""Figure 5 of Paper II: CA-125 sensitivity by the number of screens before the change point (annual schedule).
Usage: python3 figure5_ca125_sensitivity.py CA125_SENSITIVITY_CSV OUT_PNG
The CSV is ca125_sensitivity.csv written by ca125_tables.py. Error bars are 95% binomial intervals."""
import sys
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = pd.read_csv(sys.argv[1]); D = D[D.schedule == "annual x7"]
strata = ["no screen before change (baseline not identified)", "1 screen before change", "2 screens before change", "3+ screens before change"]
rules = [("ST", "single threshold", "s", "#888888"), ("OWN", "own screens only", "^", "#4060a8"),
         ("PEB", "own screens + population prior", "o", "#c84040"), ("ROCA", "change-point Bayes factor", "D", "#50a060")]
panels = [("reference", "Reference population"), ("African (Pauler 2001)", "Baseline 0.46 log lower than prior")]
fig, axs = plt.subplots(1, 2, figsize=(10, 4), sharey=True)
for ax, (g, title), letter in zip(axs, panels, "ab"):
    for j, (r, lab, mk, col) in enumerate(rules):
        for i, st in enumerate(strata):
            row = D[(D.group == g) & (D.rule == r) & (D.stratum == st)].iloc[0]
            p, n = row.sensitivity, row.n_cases
            ax.errorbar(i + (j - 1.5) * 0.16, p, yerr=1.96 * np.sqrt(p * (1 - p) / n), fmt=mk, color=col, ms=7, label=lab if i == 0 else None)
    ax.set_xticks(range(4)); ax.set_xticklabels(["0\n(not identified)", "1", "2", "3+"])
    ax.set_xlabel("Screens before the change point"); ax.set_title(title, loc="left")
    ax.text(-0.18, 1.02, letter, transform=ax.transAxes, fontweight="bold", fontsize=13)
    ax.set_ylim(0.2, 0.75); ax.grid(axis="y", lw=0.5, alpha=0.6)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
axs[0].set_ylabel("Cancers flagged before\nclinical diagnosis")
fig.legend(*axs[0].get_legend_handles_labels(), loc="lower center", ncol=4, frameon=False)
fig.tight_layout(rect=(0, 0.08, 1, 1)); fig.savefig(sys.argv[2], dpi=200)
