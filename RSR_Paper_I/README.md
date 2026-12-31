# RSR: Reference State Recovery

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25663185.svg)](https://doi.org/10.5281/zenodo.25663185)

**Reference State Recovery: Identifying an Unobserved Counterfactual Equilibrium**

Paper 1, Version 2.1.0. Pure theory with no real data; every closed form is checked numerically by the Python scripts in this repository.

A system sits in a stable state. Something changes it once (a disease, damage, a fault), and it settles into a new stable state. In many instances, we may only be able to measure the system only after the change as Pre-onset data may not exist or corrupt. We want the state it would be in now if the change had never happened. The paper calls that state the **reference**.

The paper's answer has two parts.

1. **The changed system alone is not enough.** Measuring the changed system pins the reference down only partly. Some directions always stay free, and the paper says exactly which ones (Theorem 3.2).
2. **Outside information closes the gap, and it comes from three places.** The paper calls these **routes**, and gives one rule that says when they are enough, alone or together (Theorem 9.1).

## Words used

| Word | Meaning |
|---|---|
| unit | the system being studied: one person, one structure, one machine |
| alteration | the one-time change, written (Δ, b): a change in the system's rates Δ and in its forcing b |
| reference | the state the unit would occupy now without the alteration, written m₀ |
| channel | where the alteration can act, written Δ = UF: U (known) says which parts can change, F (unknown) says by how much |
| identified | pinned down uniquely by the data |
| identified set | every reference that fits the data; when it has one point, the reference is identified |
| nuisance | an unknown that is not wanted but has to be estimated too, such as a sensor's drift |
| information | Fisher information: how sharply the data fix an unknown; its inverse is the best possible variance |

## The question

The altered system is observed, so its rates A′ and forcing g̃ are known. Everything it says about the reference is one identity, A′m₀ + g̃ = Δm₀ + b (Proposition 2.2). What can be learned therefore depends on what is known about the alteration. The paper asks:

- **Identification.** Which references fit the altered system when the alteration acts through a known channel?
- **Outside information.** What further information identifies the reference?
- **Pooling.** When do sources that fail alone identify the reference together, and how precisely?

## How it works together

**Step 1: what the altered system leaves open.** If we know where the alteration can act, every part of the system it cannot reach still obeys its old law. Those preserved laws narrow the reference down to a flat set with one free direction for each channel. Stability of the old system removes at most one point or one half-line from that set (Theorem 3.2). So the altered system alone never identifies the reference; each free direction has to be closed by outside information.

**Step 2: three routes supply the outside information.**

| Route | Source | Example |
|---|---|---|
| Route 1 | the unit's own data after the alteration | later readings of a sensor on the same structure |
| Route 2 | other units | identical sensors on undamaged structures |
| Route 3 | records and preserved laws of the unit | a log written before the damage; a conservation law |

**Step 3: stack the routes and pool their information.** Each route contributes a block of data, and each block says how the data move when the unknowns move (a block of the Jacobian J). Stacking the blocks gives one "master J". From it the paper computes one number for a single target, or one matrix in general: the **pooled information** I_S^eff, which is the information about the reference left after the nuisances have been estimated.

**Step 4: one rule decides (Theorem 9.1).**

- With no route, the reference is not identified.
- A set of routes identifies the reference **if and only if** its pooled information is positive (positive definite, for several targets). Put simply, a direction stays free only if *every* route leaves it free. Two routes that each fail can succeed together if each sees what the other misses.
- The best possible variance is the inverse of the pooled information, and adding a route never makes it worse.
- A prior, such as a population average, improves precision but never counts towards identification.

The paper works through four ways the routes combine (Section 8):

| Use case | When | What happens |
|---|---|---|
| Complementary routes | no single source is enough | routes that each fail identify the reference together |
| Concurrent validation | two or more sources each suffice | estimates are pooled, and a χ² test checks that they agree |
| Two routes | exactly two sources exist | each pair works its own way: the cohort calibrates the unit's read-out (1 and 2); records fix some directions and later data the rest (1 and 3); records plus a cohort prior (2 and 3) |
| Route 1 alone | only the unit's own later data | recovery rests on a rule fixed in advance, and a fault the model can imitate cannot be detected |

**Route diagrams make this computable by hand (Proposition 4.3).** When each measurement involves at most two unknowns, draw a node for each unknown and a ground node. Each measurement is an edge with a weight (its precision) and a gain. Then:

- the reference is identified if its node connects to ground, or sits on a loop whose gains do not multiply to 1;
- nuisance nodes can be removed with three rules (series, parallel, loop), and what is left between the reference and ground is the pooled information;
- each closed cycle is one check that the data agree.

## A worked example (Example 8.3, complementary routes)

A strain gauge on a damaged bridge deck reads the reference plus the gauge's unknown drift: y₁ = ψ + c + noise, with noise standard deviation 6 (Route 1). Four gauges from the same batch sit on undamaged decks and read only the drift: y = c + noise, standard deviation 8 each (Route 2).

<p align="center"><img src="paper/figs/rd_ex_complement.png" width="360" alt="Route diagram for Example 8.3: the reference node joined to the drift node, which has four edges to ground"></p>

- **Route 1 alone** cannot separate ψ from c: there is no path from ψ to ground, so its information is 0.
- **Route 2 alone** says nothing about ψ: its information is also 0.
- **Together**, the path ψ → c → ground exists. The four gauges in parallel give weight 4/64 = 1/16, and the series rule gives

  I = (1/36 × 1/16) / (1/36 + 1/16) = 1/52, so the standard deviation of the estimate is √52 ≈ 7.21.

The estimate is y₁ minus the mean of the four gauges. With true values ψ = 400 and c = 25, one simulated draw gives 407.5, and over 200,000 simulated draws the standard deviation is 7.23, matching the 7.21 read off the diagram. The diagram also has three closed cycles among the four gauges: three checks that the batch drifts alike. `checks/checks_diagrams.py` reproduces every number here.

## What the paper covers, section by section

- **Section 3, what a known channel hides.** The channel theorem (Theorem 3.2); the unrestricted alteration (Corollary 3.4); a bound on the alteration's size (Proposition 3.5). Subsection 3.1 treats alterations that keep the sign of every rate: the tree sign law (Theorem 3.6), where stability cuts sign classes (Proposition 3.7), reciprocal trees (Theorem 3.8), bounds for chains (Proposition 3.9) and the exact length-3 classification (Theorem 3.10). The length-4 counts (157 potentially stable classes, 35 with a cut) are exact and computer-assisted; the law for chains of any length is open.
- **Section 4, one criterion for every route.** Local identification (Theorem 4.1), the precision bound, and route diagrams (Proposition 4.3).
- **Section 5, Route 1.** Drift, the angle law, memory and its horizon, two-unit ratio cancellation, and invariants. Theorem 5.10 says which quantities an alteration through a channel cannot touch, so that the unit itself keeps them. Subsection 5.4 asks how long an oscillating unit remembers its phase (Theorem 5.16).
- **Section 6, Route 2** and **Section 7, Route 3**, each with its own route diagram.
- **Section 8, routes together.** Pooled identification (Lemma 8.1) and the four use cases, each with its theorem and a worked example (Examples 8.3, 8.5, 8.7 and 8.11).
- **Section 9, the central thesis** (Theorem 9.1), and **Section 10, scope.**

The tools are standard: identification theory, Fisher information, gain graphs and Kron reduction. Supplement S4 of the paper sets each known result against what is added. What it lists as added comes from a literature search, not a proof that nothing earlier exists.

The clinical companion (Paper II) and the reconstruction horizon note (Paper III) are in [`../RSR_Paper_II`](../RSR_Paper_II) and [`../RSR_Paper_III`](../RSR_Paper_III).

## Folder layout

All paths below are inside `RSR_Paper_I/`.

| Path | Contents |
|---|---|
| `paper/main.tex` | LaTeX source. The references are typed in the document; there is no `.bib` file. |
| `paper/RSR_pure_theory.pdf` | Compiled PDF, Version 2: the main text, then the declarations and references, then the supplementary material (long proofs, numerical checks, moved results, the known-versus-new table). |
| `paper/figs/` | Figures 1 to 4 (`fig*.png`) and the route diagrams (`rd_*.png`). |
| `checks/checks_paper1.py` | Numerical checks of the closed forms carried over from Version 1. Seeds 20261217 to 20261220. Writes `checks_paper1.json`. |
| `checks/figures_paper1.py` | Draws Figures 1 to 4 and prints the numbers beside them (`figures_paper1_output.txt`). Seed 20261221. |
| `checks/checks_audit8b.py` | Regression checks for the independent audit of draft 8, plus text checks on `paper/main.tex`. Seed 20261222. Writes `checks_audit8b.json`. |
| `checks/checks_diagrams.py` | Route diagrams: the identification rule against the rank test, the elimination rules against the Schur complement, and the four worked examples. Seed 20261224. Writes `checks_diagrams.json`. |
| `checks/figure_route_diagrams_split.py` | Draws the route diagrams (`paper/figs/rd_*.png`) with the numbers from `checks_diagrams.json`. |
| `checks/checks_rebuild.py` | Version 2 checks: the channel theorem by direct numerical search, the size remark, Theorem 5.10 and the mass-balance example, the conformal channel with estimated scores, and the bounded-bias interval. Seed 20261226. Writes `checks_rebuild.json`; the console output of the committed run is `checks_rebuild_output.txt`. |
| `checks/checks_sign_trees_phase.py` | Section 3.1 and Section 5.4: the tree sign law against the path expansion, the stability cut, reciprocal trees, and the phase-information cap. Seeds 20261227 to 20261229. Output in `checks_sign_trees_phase_output.txt`. |
| `checks/checks_chains_phase.py` | Chains (tridiagonal sign patterns) and the exact phase-information formula with shear. Seed 20261229. Output in `checks_chains_phase_output.txt`. |
| `checks/checks_signs_exact.py` | Exact rational checks of the length-4 chain and star counterexamples (Remark 3.11). No randomness. |
| `checks/length3_witnesses.py` | Re-checks in exact arithmetic one stable witness for each of the 30 (sign class, signature) pairs that occur on a length-3 chain (Theorem 3.10). No randomness. |
| `checks/length3_resolve.wl` | Wolfram Language: certifies the other 258 length-3 pairs empty by quantifier elimination (cylindrical algebraic decomposition). Needs Mathematica or the Wolfram Engine. Output in `length3_resolve_output.txt`. |
| `checks/length4_exact.py` | Decides every length-4 (sign class, signature) pair in rational arithmetic and gives the counts in Remark 3.11: 157 potentially stable classes, 35 with a cut. Reads `length4_witnesses.json` and `length4_certificates.json`. No randomness. Output in `length4_exact_output.txt`. |
| `checks/checks_length4_search.py` | Length-4 chains: which signatures occur under stability. The earlier search, which found 156 of the 157 classes; each pair found is certified by an exact Routh–Hurwitz check. Seed 20261230. Writes `length4_table.csv`. |
| `checks/checks_referee.py` | The constructive proof of Theorem 3.2(c) and the sign rule of 3.2(d) with zero entries, exact rows in route diagrams (Proposition 4.3(e)), the nonlinear gauge (Proposition 10.1) and the large-`v` rate in Theorem 5.16(b). Seed 20261231. Output in `checks_referee_output.txt`. |
| `checks/checks_gaps.py` | The results that had no check of their own: the master identity (Proposition 2.2), efficient information (Theorem 4.2), conservation and balance laws (Corollary 5.8), what an invariant escapes (Theorem 5.13), bias and detection (Corollary 8.9) and the recovery problem in one display (Theorem 9.1(c), (d), Eqs. (32) to (34)). Seed 20261232. Writes `checks_gaps.json`; output in `checks_gaps_output.txt`. |
| `checks/checks_excluded_point.py` | What Theorem 3.2(c) removes from the flat: the whole ray, the origin, one point or nothing, one exact instance each, and a search showing that for A′ = diag(−1, −2, −3), g̃ = (1, 1, 1) the single point −g̃ is excluded and its neighbours are not. Seed 20261233. Output in `checks_excluded_point_output.txt`. |
| `checks/length3_exact.py` | The length-3 classification (Theorem 3.10) in exact rational arithmetic, standard library only: the same 288 pairs as `length3_resolve.wl`, by recursion, inertia, rational witnesses and polynomial certificates (`length3_cell_witnesses.json`, `length3_certificates.json`), and the same counts {288, 30, 258, 25}, so the Wolfram result can be reproduced without Wolfram. No randomness. Writes `length3_exact.json`. |
| `checks/run_all_checks.py` | Reruns every script above in a temporary copy and compares each output file and console record with the committed one, byte for byte. `--skip-slow` leaves out `checks_rebuild.py`; `--figures` also runs the figure scripts. Exit status 0 when all match. |
| `arxiv/` | arXiv package for Version 2: source tarball (`main.tex` and `figs/`, as built by the release script) and plain-text abstract. |
| `release/` | Scripts that build the Zenodo release (`build_zenodo_release.sh`, metadata in `zenodo_meta.py`). `release/zenodo_v1/` and `release/zenodo_v2/` are built release folders, each a snapshot of the commit it names; v1 was built before the move to this repository and still names the old address `medtechNelson/RSR`. |
| `../APACHE-LICENSE`, `../LICENSE-CC-BY-4.0.txt`, `../NOTICE` (repository root) | The two licences and the notice that says which covers what (see [Licence](#licence)). |

Supplement S2 of the paper names, for each row of its table, the script and seed that produced the numbers, and pins the `checks/` folder by its git tree identifier (`git rev-parse HEAD:RSR_Paper_I/checks`; the folder kept the same tree identifier when it moved here).

## Build and run the checks

Build the paper (pdflatex, three runs so that references settle):

```bash
cd paper
pdflatex main.tex && pdflatex main.tex && pdflatex main.tex
```

Run the checks. They need Python 3 with `numpy` and `scipy`; the Section 3.1 and 5.4 checks also need `sympy` and `networkx`, and the figure scripts need `matplotlib`:

```bash
cd checks
python checks_paper1.py          # about 35 seconds
python checks_audit8b.py
python checks_diagrams.py
python checks_rebuild.py         # about 10 minutes; numerical searches
python checks_sign_trees_phase.py > checks_sign_trees_phase_output.txt
python checks_chains_phase.py > checks_chains_phase_output.txt
python checks_signs_exact.py > checks_signs_exact_output.txt
python length3_witnesses.py > length3_witnesses_output.txt
python checks_length4_search.py > checks_length4_search_output.txt   # a few minutes
python length4_exact.py > length4_exact_output.txt
python checks_referee.py > checks_referee_output.txt   # about 3 minutes
python checks_excluded_point.py > checks_excluded_point_output.txt   # about 2 minutes
wolframscript -file length3_resolve.wl   # optional; needs Mathematica or the Wolfram Engine
python figures_paper1.py ../paper/figs > figures_paper1_output.txt
python figure_route_diagrams_split.py
```

Each check script writes a JSON or text file next to itself. Same seed, same numbers: rerunning a script reproduces its committed output. The figure scripts reproduce the figures' content; the PNG files can differ by a few pixels between machines because of fonts.

To build the Zenodo release folder and upload files from a commit: `VERSION=v2 RSR_Paper_I/release/build_zenodo_release.sh <commit>` (add `SKIP_SLOW=1` to skip `checks_rebuild.py`). The script stops if the Declarations section of `main.tex` has changed from the approved text.

## How to cite

Igbiriki, N. D. (2026). Reference State Recovery: Identifying an Unobserved Counterfactual Equilibrium (Version 2.1.0). Zenodo. https://doi.org/10.5281/zenodo.25663185

```bibtex
@misc{igbiriki2026rsr,
  author    = {Igbiriki, Nelson Dorbo},
  title     = {Reference State Recovery: Identifying an Unobserved Counterfactual Equilibrium},
  year      = {2026},
  publisher = {Zenodo},
  version   = {2.1.0},
  doi       = {10.5281/zenodo.25663185},
  url       = {https://doi.org/10.5281/zenodo.25663185},
  note      = {Preprint, Version 2.1.0}
}
```

Citation metadata is in [`CITATION.cff`](../CITATION.cff), so GitHub shows a "Cite this repository" button.

DOI of Version 2.1.0: https://doi.org/10.5281/zenodo.25663185

All versions (concept DOI, always resolves to the latest): [10.5281/zenodo.25627838](https://doi.org/10.5281/zenodo.25627838).

Previous version, Version 2: [10.5281/zenodo.25627839](https://doi.org/10.5281/zenodo.25627839).

## Licence

The repository holds two kinds of work under two licences.

| What | Licence | Licence file |
|---|---|---|
| The paper: its text and figures in `paper/` (`main.tex`, `figs/`), the compiled PDF, and the Word and Markdown versions built from it | Creative Commons Attribution 4.0 International (CC BY 4.0) | [`LICENSE-CC-BY-4.0.txt`](../LICENSE-CC-BY-4.0.txt) |
| The code: every script in `checks/` and `release/` | Apache License, Version 2.0 | [`APACHE-LICENSE`](../APACHE-LICENSE) |

[`NOTICE`](../NOTICE) states this split, the copyright and how to credit the work. Under Apache-2.0, anyone who redistributes the code must keep the NOTICE file with it. Under CC BY 4.0, anyone who reuses the paper or its figures must credit the author, link the licence and say what they changed.

Copyright 2026 Nelson Dorbo Igbiriki.

## Contact

Nelson Dorbo Igbiriki. Questions and corrections: open an issue on this repository.

