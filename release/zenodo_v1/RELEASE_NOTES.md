# Release notes: Reference State Recovery, Version 1

- Source commit: `02d9841c02cf30180dd3fbe4de780245cc8bc3e3` (2026-12-19T14:41:02+00:00) of https://github.com/medtechNelson/RSR
- SHA-256 of paper/main.tex: `f855b05e00f638b283726b6256b07afbb19ec85d05510943433d4c6fa681aaf3`
- SHA-256 of the Declarations section (from `\section*{Declarations}` to `\section*{References}`): `4db8b76dd985d99b56b1dd2d8e1f28050d93d84b1fa1ae4661851bfff0e8590b`, unchanged from the approved text
- PDF: pdflatex x3, 37 pages, 0 overfull boxes
- Checks: 13 of 13 audit regression checks pass; both JSON files were regenerated for this release: checks_paper1.json identical to the committed copy; checks_audit8b.json identical to the committed copy;
- Tools: pdfTeX 3.141592653-2.6-1.40.25 (TeX Live 2023/Debian); pandoc 3.1.3; Python 3.13.18, numpy 2.5.3, scipy 1.18.1
- Markdown and Word were made with pandoc from a copy of main.tex in which each \ref was replaced by the number in the PDF and ", page N" pointers to the supplement were dropped; theorem, section, figure and table numbers were then set to the PDF's (release/fix_md.py), and Word was made from that Markdown. The paper source itself is not changed. The PDF is the version of record; equations in the Word file are native Word equations and may need a look.
- Rebuild: `release/build_zenodo_release.sh <commit>`. A later commit gives a different hash here and different file hashes.
