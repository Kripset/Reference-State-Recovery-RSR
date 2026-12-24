# Release notes: Reference State Recovery: Identifying an Unobserved Counterfactual Equilibrium, Version 2

- Source commit: `a7d3e39559a53d30070e0d02c668bd69426eb6b6` (2026-12-24T21:24:23+00:00) of https://github.com/Kripset/Reference-State-Recovery-RSR
- SHA-256 of paper/main.tex: `fc0d8c8f939f3733a67c53014eb0387b8ff29ae080ac90d8cc349ae500806053`
- SHA-256 of the Declarations section (from `\section*{Declarations}` to `\section*{References}`): `55cce823e0fcfe31bf9b98bc55943d963eda67ae31732517e73024df5bfaa20e`, unchanged from the approved text
- PDF: pdflatex x3, 59 pages, 0 overfull boxes
- Checks: 13 of 13 audit regression checks pass; the JSON files were regenerated for this release: checks_paper1.json identical to the committed copy; checks_audit8b.json identical to the committed copy; checks_diagrams.json identical to the committed copy; checks_rebuild.json identical to the committed copy;
- Tools: pdfTeX 3.141592653-2.6-1.40.25 (TeX Live 2023/Debian); pandoc 3.1.3; Python 3.13.18, numpy 2.5.3, scipy 1.18.1
- Markdown and Word were made with pandoc from a copy of main.tex in which each \ref was replaced by the number in the PDF and ", page N" pointers to the supplement were dropped; theorem, section, figure and table numbers were then set to the PDF's (release/fix_md.py), and Word was made from that Markdown. The paper source itself is not changed. The PDF is the version of record; equations in the Word file are native Word equations and may need a look.
- Rebuild: `release/build_zenodo_release.sh <commit>`. A later commit gives a different hash here and different file hashes.
