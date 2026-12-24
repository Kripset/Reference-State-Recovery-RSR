# Release notes: Reference State Recovery: Identifying an Unobserved Counterfactual Equilibrium, Version 2

- Source commit: `ca3321582e0bf665eff4751648589072e8be1ace` (2026-12-24T21:01:53+00:00) of https://github.com/Kripset/Reference-State-Recovery-RSR
- SHA-256 of paper/main.tex: `33eec5df16b1911c557517685411a178e61634ed9522b8cf96666154fc16d275`
- SHA-256 of the Declarations section (from `\section*{Declarations}` to `\section*{References}`): `362e48084f138f34bfcc8c0850f9f6c95f7039965b45b7927411c15d3e5dba98`, unchanged from the approved text
- PDF: pdflatex x3, 59 pages, 0 overfull boxes
- Checks: 13 of 13 audit regression checks pass; the JSON files were regenerated for this release: checks_paper1.json identical to the committed copy; checks_audit8b.json identical to the committed copy; checks_diagrams.json identical to the committed copy; checks_rebuild.json identical to the committed copy;
- Tools: pdfTeX 3.141592653-2.6-1.40.25 (TeX Live 2023/Debian); pandoc 3.1.3; Python 3.13.18, numpy 2.5.3, scipy 1.18.1
- Markdown and Word were made with pandoc from a copy of main.tex in which each \ref was replaced by the number in the PDF and ", page N" pointers to the supplement were dropped; theorem, section, figure and table numbers were then set to the PDF's (release/fix_md.py), and Word was made from that Markdown. The paper source itself is not changed. The PDF is the version of record; equations in the Word file are native Word equations and may need a look.
- Rebuild: `release/build_zenodo_release.sh <commit>`. A later commit gives a different hash here and different file hashes.
