# Reference State Recovery: domain-free identification theory

This is Paper 1 of the RSR work. It is pure theory, with no physiology in it.

A stable system sits at an equilibrium. It is altered once and settles somewhere else, and only the altered system is observed. The question is when the equilibrium it would occupy without the alteration (its *reference*) can be recovered, and from what.

The paper proves the following:
- The altered system alone fixes the reference only up to the whole state space minus one half-line (the gauge, Theorem 3).
- One local identification criterion and one efficient-information formula cover every route (Theorems 5 and 6).
- **Route 1** uses the unit's own later data: drift with an anchor, memory units, the angle law, the kernel-memory horizon and shared-gain cancellation (Theorems 8 to 12).
- **Route 2** uses other units: the cohort-centred estimate, point identification only under a common change, the explained-variance gain over the population average, and prior plus own data (Theorems 13 to 17).
- **Route 3** uses records and preserved laws: the counting rule and how constraints combine (Theorem 18, Proposition 19).
- Theorem 20 assembles the central thesis.

The application to human baselines is a separate paper.

## Contents

| Path | What it is |
|---|---|
| `paper/main.tex` | LaTeX source (build with XeLaTeX, run twice) |
| `paper/RSR_pure_theory.pdf` | Built PDF, draft of 17 December 2026 |
| `checks/checks_paper1.py` | Numerical checks of the closed forms (numpy, scipy; seed 20261217) |
| `checks/checks_paper1.json` | Output of the checks |

## Build

```
cd paper && xelatex main.tex && xelatex main.tex
cd ../checks && python checks_paper1.py
```

## Status

This is a draft under review by the author. The theorem numbers may change between versions.

Author: Nelson Dorbo IGBIRIKI. All rights reserved until a licence is chosen.
