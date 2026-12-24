# RSR: Reference State Recovery

**Reference State Recovery: Identifying an Unobserved Counterfactual Equilibrium**

Domain-free identification theory for altered dynamical systems (Paper 1, Version 2).

A unit sits at a stable equilibrium. It is altered once, in its rates, couplings or forcing, and settles at a new equilibrium. Only the altered unit is observed. Its *reference* is the state it would occupy now without the alteration; the reference was never observed after the alteration, and often not before either. This repository holds the paper, the Python scripts that check its closed forms and draw its figures, and the scripts that build the Zenodo release.

## The question

The altered system is observed, so its rates A′ and forcing g̃ are known. Everything it says about the reference m₀ is one identity, A′m₀ + g̃ = Δm₀ + b (Proposition 2.2), so what can be learned depends on what is known about the alteration (Δ, b). The paper asks:

- **Identification.** Which references are consistent with the altered system, that is, what is the identified set, when the alteration acts through a known channel, Δ = UF with U known and F free?
- **Outside information.** What further information identifies the reference: the unit's own later data (Route 1), other units (Route 2), or records and preserved laws of the unit (Route 3)?
- **Pooling.** When do routes that fail alone identify the reference together, and with what precision?

## What the paper covers

The system is linear and stable near equilibrium. Theorem numbers below are those of Version 2.

- **What a known alteration channel hides** (Section 3). The alteration acts as Δ = UF with the channel U known and F free. The channel theorem (Theorem 3.2) says which references are consistent with the altered system: the solutions of the laws the channel cannot reach, minus at most one closed half-line. The unrestricted alteration is Corollary 3.4; a bound on the size of the alteration gives Proposition 3.5.
- **One criterion for every route** (Section 4). Local identification by a Jacobian-kernel condition (Theorem 4.1), and precision set by the part of the reference's loading that the nuisances cannot imitate. When every datum involves at most two unknowns, the pooled information can be drawn as a weighted graph, a route diagram, and identification, precision and the number of agreement checks read off it (Proposition 4.3).
- **Route 1, the unit's own later data** (Section 5). Drift, the angle law, kernel memory and its horizon, shared-gain cancellation, and invariants. Theorem 5.10 says what a channel leaves readable: the linear invariants of channel alterations are exactly the rows that vanish on the channel's reachable subspace.
- **Route 2, other units** (Section 6) and **Route 3, records and preserved laws** (Section 7). Each route section has its own route diagram.
- **Routes together** (Section 8). One pooled information matrix decides whether a set of routes identifies the reference (Lemma 8.1). One subsection per case: complementary routes, concurrent validation, two routes, and Route 1 alone. Each has its theorem and a worked example with numbers (Examples 8.3, 8.5, 8.7 and 8.11).
- **The central thesis** (Theorem 9.1). Under the paper's assumptions A1 to A3: with no route, the reference is not identified; a set of routes identifies the target if and only if its pooled efficient information is positive definite (with exact records, if and only if the records' kernel meets the information's kernel only at zero); and every locally unbiased estimator has covariance at least the inverse of that information, a bound that adding a route never raises. A prior adds precision but never decides identification.

The tools are standard, from identification theory, Fisher information, gain graphs and Kron reduction. Supplement S4 of the paper sets each known result against what is added, and the novelty claims there come from a literature search, not a proof that nothing earlier exists.

A companion paper applying the results to the recovery of human baselines is planned; it is not in this repository.

## Repository layout

| Path | Contents |
|---|---|
| `paper/main.tex` | LaTeX source. The references are typed in the document; there is no `.bib` file. |
| `paper/RSR_pure_theory.pdf` | Compiled PDF, Version 2, 45 pages: main text pages 1 to 29, declarations and references from page 30, supplementary material (long proofs, numerical checks, moved results, the known-versus-new table) from page 34. |
| `paper/figs/` | Figures 1 to 4 (`fig*.png`) and the route diagrams (`rd_*.png`). |
| `checks/checks_paper1.py` | Numerical checks of the closed forms carried over from Version 1. Seeds 20261217 to 20261220. Writes `checks_paper1.json`. |
| `checks/figures_paper1.py` | Draws Figures 1 to 4 and prints the numbers beside them (`figures_paper1_output.txt`). Seed 20261221. |
| `checks/checks_audit8b.py` | Regression checks for the independent audit of draft 8, plus text checks on `paper/main.tex`. Seed 20261222. Writes `checks_audit8b.json`. |
| `checks/checks_diagrams.py` | Route diagrams: the identification rule against the rank test, the elimination rules against the Schur complement, and the four worked examples. Seed 20261224. Writes `checks_diagrams.json`. |
| `checks/figure_route_diagrams_split.py` | Draws the route diagrams (`paper/figs/rd_*.png`) with the numbers from `checks_diagrams.json`. |
| `checks/checks_rebuild.py` | Version 2 checks: the channel theorem by direct numerical search, the size remark, Theorem 5.10 and the mass-balance example, the conformal channel with estimated scores, and the bounded-bias interval. Seed 20261226. Writes `checks_rebuild.json`; the console output of the committed run is `checks_rebuild_output.txt`. |
| `arxiv/` | arXiv package from Version 1: source tarball and plain-text abstract. Not yet rebuilt for Version 2. |
| `release/` | Scripts that build the Zenodo release (`build_zenodo_release.sh`, metadata in `zenodo_meta.py`). `release/zenodo_v1/` is the built Version 1 release folder. |

Supplement S2 of the paper names, for each row of its table, the script and seed that produced the numbers.

## Build and run the checks

Build the paper (pdflatex, three runs so that references settle):

```bash
cd paper
pdflatex main.tex && pdflatex main.tex && pdflatex main.tex
```

Run the checks. They need Python 3 with `numpy` and `scipy`; the figure scripts also need `matplotlib`:

```bash
cd checks
python checks_paper1.py          # about 35 seconds
python checks_audit8b.py
python checks_diagrams.py
python checks_rebuild.py         # about 10 minutes; numerical searches
python figures_paper1.py ../paper/figs > figures_paper1_output.txt
python figure_route_diagrams_split.py
```

Each check script writes a JSON file next to itself. Same seed, same numbers: rerunning a script reproduces its committed JSON. The figure scripts reproduce the figures' content; the PNG files can differ by a few pixels between machines because of fonts.

To build the Zenodo release folder and upload files from a commit: `VERSION=v2 release/build_zenodo_release.sh <commit>` (add `SKIP_SLOW=1` to skip `checks_rebuild.py`). The script stops if the Declarations section of `main.tex` has changed from the approved text.

## How to cite

Igbiriki, N. D. *Reference State Recovery: Identifying an Unobserved Counterfactual Equilibrium*. Preprint, Version 2.

Citation metadata is in [`CITATION.cff`](CITATION.cff), so GitHub shows a "Cite this repository" button.

Zenodo DOI: to be added when Version 2 is deposited.

## Licence

All rights reserved. A licence will be stated here once the author confirms one.

## Contact

Nelson Dorbo Igbiriki. Questions and corrections: open an issue on this repository.
