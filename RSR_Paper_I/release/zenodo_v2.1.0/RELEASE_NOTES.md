# Release notes: Reference State Recovery: Identifying an Unobserved Counterfactual Equilibrium, Version 2.1.0

- Source commit: `8d8cf4805ca8403672022b61e40c4de8e9bc51d3` (2026-12-26T18:06:13+00:00) of https://github.com/Kripset/Reference-State-Recovery-RSR
- SHA-256 of paper/main.tex: `784b2c2244e84f1c85548c764c604613d07c8d0060d2f9cce574574181e1c0b6`
- SHA-256 of the Declarations section (from `\section*{Declarations}` to `\section*{References}`): `55cce823e0fcfe31bf9b98bc55943d963eda67ae31732517e73024df5bfaa20e`, unchanged from the approved text
- PDF: pdflatex x3, 60 pages, 0 overfull boxes
- Checks: 13 of 13 audit regression checks pass; the JSON files were regenerated for this release: checks_paper1.json identical to the committed copy; checks_audit8b.json identical to the committed copy; checks_diagrams.json identical to the committed copy; checks_rebuild.json identical to the committed copy;
- Tools: pdfTeX 3.141592653-2.6-1.40.25 (TeX Live 2023/Debian); pandoc 3.1.3; Python 3.13.18, numpy 2.5.3, scipy 1.18.1
- Markdown and Word were made with pandoc from a copy of main.tex in which each \ref was replaced by the number in the PDF and ", page N" pointers to the supplement were dropped; theorem, section, figure and table numbers were then set to the PDF's (release/fix_md.py), and Word was made from that Markdown. The paper source itself is not changed. The PDF is the version of record; equations in the Word file are native Word equations and may need a look.
- Rebuild: `release/build_zenodo_release.sh <commit>`. A later commit gives a different hash here and different file hashes.
