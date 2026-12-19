# Release notes: Reference State Recovery, Version 1

- Source commit: `0c94b42d30630b38299d3efec953d351c314d8c2` (2026-12-19T17:15:48+00:00) of https://github.com/medtechNelson/RSR
- SHA-256 of paper/main.tex: `261a8aaf2bbbfddd386fea864a1c018d576ac2547d4189ed64f96c7a3c71cb0d`
- SHA-256 of the Declarations section (from `\section*{Declarations}` to `\section*{References}`): `4db8b76dd985d99b56b1dd2d8e1f28050d93d84b1fa1ae4661851bfff0e8590b`, unchanged from the approved text
- PDF: pdflatex x3, 39 pages, 0 overfull boxes
- Checks: 13 of 13 audit regression checks pass; both JSON files were regenerated for this release: checks_paper1.json identical to the committed copy; checks_audit8b.json identical to the committed copy;
- Tools: pdfTeX 3.141592653-2.6-1.40.25 (TeX Live 2023/Debian); pandoc 3.1.3; Python 3.13.18, numpy 2.5.3, scipy 1.18.1
- Markdown and Word were made with pandoc from a copy of main.tex in which each \ref was replaced by the number in the PDF and ", page N" pointers to the supplement were dropped; theorem, section, figure and table numbers were then set to the PDF's (release/fix_md.py), and Word was made from that Markdown. The paper source itself is not changed. The PDF is the version of record; equations in the Word file are native Word equations and may need a look.
- Rebuild: `release/build_zenodo_release.sh <commit>`. A later commit gives a different hash here and different file hashes.
