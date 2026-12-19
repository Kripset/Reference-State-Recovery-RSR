# RSR: Reference State Recovery

Domain-free identification theory for altered dynamical systems (Paper 1, Version 1).

A stable system sits at an equilibrium. It is altered once and settles somewhere else, and only the altered system is observed. This repository holds the paper, the scripts that check its closed forms numerically, the audit notes, and a release folder prepared for archiving.

## The question

When can the equilibrium the system would occupy without the alteration (its reference) be recovered, and from what information?

## What the paper covers

The system is linear and stable near equilibrium. Numbers below are the paper's own (Version 1).

- **What the altered system alone leaves open** (Theorem 3.1, Proposition 3.2). If the forcing may change, only the origin is excluded. Under the paper's assumption A0 with unrestricted dynamics, one closed half-line is excluded. A bound on the size of the alteration confines the reference to a bounded set.
- **One criterion for every route** (Theorems 4.1 and 4.2, Proposition 4.3). Added information identifies the reference locally exactly when its Jacobian kernel lies inside that of the reference map. Precision is set by the part of the reference's loading that nuisances cannot imitate. Misspecified nuisances give omitted-variable bias.
- **Route 1, the unit's own later data** (Theorems 5.1 to 5.5, then the invariants of Section 5.3, Definition 5.6 to Proposition 5.20). Drift, the angle law, kernel memory and its horizon, shared-gain cancellation, and invariants. Under additive noise and damped dynamics only conserved quantities keep their information indefinitely.
- **Route 2, other units** (Theorems 6.1 and 6.2, Lemma 6.3, Propositions 6.4 and 6.5). Cohort-centred estimate, shrinkage, what Route 2 can and cannot give, prior plus own data, and a split-conformal channel.
- **Route 3, records and preserved laws** (Propositions 7.1 to 7.3). Counting rule, combining constraints, and a preserved law learned from a cohort.
- **Routes together** (Lemma 8.1, Theorems 8.2 to 8.5, Corollary 8.6). One pooled information matrix decides whether a set of routes identifies the reference. Covers complementary routes, concurrent validation, pairs of routes, and Route 1 alone with its blind spot for faults inside the model's span.
- **Central thesis** (Theorem 9.1) and how information is sorted (Remark 9.2). Section 10 states the scope.

The tools are standard, from identification theory and Fisher information. The paper's section "What exists, and what we add" sets each known result against what is added, and says that the novelty claim comes from a literature search, not a proof that nothing earlier exists.

The application to human baselines is a separate paper, not in this repository.

## Repository layout

| Path | Contents |
|---|---|
| `paper/main.tex` | LaTeX source. The references are typed in the document; there is no `.bib` file. |
| `paper/RSR_pure_theory.pdf` | Compiled PDF, 39 pages: main text pages 1 to 30, references from page 31, supplementary material (long proofs, numerical checks) from page 34. |
| `paper/figs/` | The four figures, drawn by `checks/figures_paper1.py`. |
| `paper/changes/` | Redline PDFs between versions. |
| `paper/archive/` | Redlines and numbering notes from earlier drafts. |
| `checks/checks_paper1.py` | Numerical checks of the closed forms. Writes `checks_paper1.json`. |
| `checks/checks_audit8b.py` | Regression checks for the independent audit of draft 8, plus text checks on `paper/main.tex`. Writes `checks_audit8b.json`. |
| `checks/figures_paper1.py` | Draws the figures and prints the checks beside them (`figures_paper1_output.txt`). |
| `audit/` | Referee-style audit notes, a readiness check, an originality review and a response to a critique of the paper. |
| `arxiv/` | arXiv package: source tarball, plain-text abstract, submission notes (`ARXIV_SUBMISSION.md`). |
| `release/` | Scripts and checklist for the Zenodo release. `release/zenodo_v1/` is the built Version 1 release folder (paper source, checks, `CITATION.cff`, release notes, file hashes). |

## Build and run the checks

Build the paper (pdflatex, three runs so that references settle):

```bash
cd paper
pdflatex main.tex && pdflatex main.tex && pdflatex main.tex
```

Run the numerical checks. They need Python with `numpy` and `scipy`; the figure script also needs `matplotlib`:

```bash
cd checks
python checks_paper1.py
python checks_audit8b.py
```

`checks_paper1.py` takes about 35 seconds on a small cloud machine. Both scripts write a JSON file next to themselves; the committed copies come from the run made for the Version 1 release. To redraw the figures: `python figures_paper1.py ../paper/figs > figures_paper1_output.txt`.

To rebuild the release folder from a commit: `release/build_zenodo_release.sh <commit>`.

## How to cite

Igbiriki, N. D. *Reference State Recovery*. Preprint, Version 1.

A machine-readable citation file is in [`release/zenodo_v1/CITATION.cff`](release/zenodo_v1/CITATION.cff). There is no `CITATION.cff` at the top of the repository yet, so GitHub's "Cite this repository" button does not appear.

Zenodo DOI: to be added.

## Status

Paper 1 is at Version 1. `release/zenodo_v1/` was built from commit `0c94b42`. The paper in `paper/` has had one edit since then (the unified-notation change, which renames a few symbols), so the two copies differ until the release is rebuilt. The Zenodo deposit and the arXiv posting have not been made from this repository yet.

## Licence

All rights reserved. A licence will be stated here once the author confirms one.

## Contact

Nelson Dorbo Igbiriki. Questions and corrections: open an issue on this repository.
