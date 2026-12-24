# Release notes: Reference State Recovery: Identifying an Unobserved Counterfactual Equilibrium, Version 2

- Source commit: `56567fa4844c770119d958411e30f47e418233b9` (2026-12-24T20:23:13+00:00) of https://github.com/Kripset/Reference-State-Recovery-RSR
- SHA-256 of paper/main.tex: `f4d867b6f91c5c35f07eef1dbdbf98d898ae1851132051a1cee6f6541f8e17be`
- SHA-256 of the Declarations section (from `\section*{Declarations}` to `\section*{References}`): `12b99228400b5030fbea258d108b8be25f2c50ab3c85fd662c22cde4b3fed0a8`, unchanged from the approved text
- PDF: pdflatex x3, 59 pages, 0 overfull boxes
- Checks: 13 of 13 audit regression checks pass; the JSON files were regenerated for this release: checks_paper1.json identical to the committed copy; checks_audit8b.json identical to the committed copy; checks_diagrams.json identical to the committed copy; checks_rebuild.json identical to the committed copy;
- Tools: pdfTeX 3.141592653-2.6-1.40.25 (TeX Live 2023/Debian); pandoc 3.1.3; Python 3.13.18, numpy 2.5.3, scipy 1.18.1
- Markdown and Word were made with pandoc from a copy of main.tex in which each \ref was replaced by the number in the PDF and ", page N" pointers to the supplement were dropped; theorem, section, figure and table numbers were then set to the PDF's (release/fix_md.py), and Word was made from that Markdown. The paper source itself is not changed. The PDF is the version of record; equations in the Word file are native Word equations and may need a look.
- Rebuild: `release/build_zenodo_release.sh <commit>`. A later commit gives a different hash here and different file hashes.
