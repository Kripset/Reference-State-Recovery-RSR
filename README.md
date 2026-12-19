# RSR: Reference State Recovery, domain-free identification theory

This is Paper 1 of the RSR work. It is pure theory, with no physiology in it.

A stable system sits at an equilibrium. It is altered once and settles somewhere else, and only the altered system is observed. The question is when the equilibrium it would occupy without the alteration (its *reference*) can be recovered, and from what.

The paper proves the following:
- The altered system alone fixes the reference only up to the whole state space minus one half-line (the gauge, Theorem 3.1); a norm-class bound gives a set instead (Proposition 3.2, after Rigal and Gaches 1967).
- One local identification criterion and one efficient-information formula cover every route (Theorems 4.1 and 4.2).
- **Route 1** uses the unit's own later data: drift (the identified set over unknown starts, and when a known law pins it down), memory units, the angle law, the kernel-memory horizon and shared-gain cancellation (Theorems 5.1 to 5.5), and invariants: every strict recovery reads one; under additive noise and damped dynamics, lasting information lives only in conservation laws; clocked elements break the flat path (Definition 5.6 to Proposition 5.20).
- **Route 2** uses other units: the cohort-centred estimate, point identification only under a common change, the explained-variance gain over the population average, and prior plus own data (Theorems 6.1 and 6.2, Lemma 6.3, Propositions 6.4 and 6.5).
- **Route 3** uses records and preserved laws: the counting rule, how constraints combine, and a preserved law learned from a cohort (Propositions 7.1 to 7.3).
- **Routes together**: pooled identification, complementary routes that fail alone and succeed jointly, concurrent validation with an agreement statistic and a separate specification test, the three two-route mechanisms, and the Route 1 only case (Lemma 8.1, Theorems 8.2 to 8.5, Table 2).
- Theorem 9.1 assembles the central thesis. Remark 9.2 says how information is sorted into the three routes; that sorting is a convention, not a theorem.

The application to human baselines is a separate paper.

## Contents

| Path | What it is |
|---|---|
| `paper/main.tex` | LaTeX source (builds with pdflatex or XeLaTeX; run twice) |
| `paper/RSR_pure_theory.pdf` | Built PDF, draft 8 of 17 December 2026 with the independent-audit fixes: 29 pp main text and references (boxed J blocks, four figures) then 6 pp Supplementary material (S1 long proofs, S2 numerical checks), one document |
| `paper/NUMBERING_draft7_to_8.md` | What moved or was added from draft 7 to the current version (nothing renumbered) |
| `paper/figs/` | The four figures, drawn by `checks/figures_paper1.py` (seed 20261221) |
| `checks/figures_paper1.py` | Draws the figures and prints the check next to each (Monte Carlo, quadrature, Jacobian) |
| `checks/checks_paper1.py` | Numerical checks of the closed forms (numpy, scipy; seeds 20261217 to 20261220) |
| `checks/checks_paper1.json` | Output of the checks |
| `checks/checks_audit8b.py` | Regression checks, one per finding of the independent audit of draft 8 (seed 20261222), plus text checks on `paper/main.tex` |
| `checks/checks_audit8b.json` | Output of those checks |
| `paper/changes/` | Tracked-changes PDFs for the current version: draft 7 to 8, the readiness fixes and the audit fixes (latexdiff) |
| `paper/archive/` | Tracked-changes PDFs and numbering notes for drafts 1 to 7 |
| `audit/` | Audit reports on the paper (referee audit of draft 3.1, originality and readiness checks of draft 8, independent audit of draft 8) and the scripts they used |
| `release/` | Zenodo release, Version 1: `zenodo_v1/` (source, figures, checks and outputs, README, CITATION.cff, .zenodo.json, release notes with the source commit), the build script `build_zenodo_release.sh` that rebuilds it and the upload files from any commit, and `ZENODO_UPLOAD_CHECKLIST.md` |
| `arxiv/` | arXiv package: source tarball (main.tex and figures, compiles with pdflatex), plain-text metadata abstract, and the fields to enter (`ARXIV_SUBMISSION.md`) |

## Build

```
cd paper && pdflatex main.tex && pdflatex main.tex
cd ../checks && python checks_paper1.py && python checks_audit8b.py
```

## Status

This is a draft under review by the author. The theorem numbers may change between versions.

Author: Nelson Dorbo IGBIRIKI. All rights reserved until a licence is chosen.
