# Reference State Recovery, Version 1 (Zenodo release)

Nelson Dorbo Igbiriki. Preprint, pure theory, no real data.

This folder is the release of Paper 1 as deposited on Zenodo. It was built by `release/build_zenodo_release.sh` from commit `02d9841c02cf30180dd3fbe4de780245cc8bc3e3` (2026-12-19T14:41:02+00:00) of https://github.com/medtechNelson/RSR. The paper source here is byte-identical to `paper/main.tex` and `paper/figs/` at that commit.

## Contents

| Path | What it is |
|---|---|
| `paper/main.tex` | LaTeX source. Builds with pdflatex, run three times. No .bib file: the references are typed in the document. |
| `paper/figs/` | The four figures, drawn by `checks/figures_paper1.py` (seed 20261221). |
| `checks/checks_paper1.py` | Numerical checks of the closed forms (seeds 20261217 to 20261220). |
| `checks/checks_paper1.json` | Its output, from the run made for this release. |
| `checks/checks_audit8b.py` | Regression checks for the independent audit of draft 8 (seed 20261222), plus text checks on `paper/main.tex`. |
| `checks/checks_audit8b.json` | Its output, from the run made for this release. |
| `checks/figures_paper1.py`, `checks/figures_paper1_output.txt` | Figure script and the checks it printed when the committed figures were drawn. The figures were not redrawn for this release. |
| `CITATION.cff` | How to cite this release. |
| `.zenodo.json` | Zenodo metadata. The description is the paper's abstract. |
| `RELEASE_NOTES.md` | Commit, tool versions, check results and file hashes. |
| `MANIFEST.sha256` | SHA-256 of every file in this folder. |

## Build

```
cd paper && pdflatex main.tex && pdflatex main.tex && pdflatex main.tex
cd ../checks && python checks_paper1.py && python checks_audit8b.py
```

The checks need Python 3 with numpy and scipy.

## Licence

Not yet chosen. Until the author confirms a licence, all rights are reserved. Proposed: CC BY 4.0 for the paper (text and figures) and MIT for the code in `checks/`.
