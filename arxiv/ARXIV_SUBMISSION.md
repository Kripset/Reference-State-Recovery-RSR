# arXiv package for Paper 1: Reference State Recovery

Prepared 17 Dec 2026 from the paper with the independent-audit fixes (repo commit ee0e77a). The paper itself is unchanged: same main.tex, same full abstract in the PDF, same declarations.

## Files

| File | What it is |
|---|---|
| `RSR_arxiv_source.tar.gz` | Upload this. Contains `main.tex` and `figs/` (4 PNGs) only. No .bib is needed: the references are typed in the document. No aux, log or PDF files. 711 KB. |
| `arxiv_abstract.txt` | Paste into the arXiv Abstract field. Plain ASCII, one paragraph, 1,887 characters (limit 1,920), 311 words. |
| `RSR_arxiv_pdflatex_test_build.pdf` | What arXiv should produce: the tarball unpacked into an empty folder and compiled with pdflatex (TeX Live 2023), 35 pages, 0 errors, 0 overfull boxes, 0 warnings. |

The source compiles with pdflatex, which is arXiv's default engine. It needs no XeLaTeX features (no fontspec), so nothing had to change. arXiv offers TeX Live 2023 and 2025, with 2025 as the default; either should work.

One cosmetic point: in this container one text-companion glyph is drawn from a bitmap (Type 3) font because the cm-super fonts are not installed here. arXiv's TeX Live has them, so its build will use outline fonts.

## Metadata to enter

- **Title:** Reference State Recovery (your chosen title; ASCII, no change needed)
- **Authors:** Nelson Dorbo Igbiriki. arXiv asks that names are not in all capitals, so type the surname as Igbiriki in the form. The PDF title page can keep its own style.
- **Abstract:** contents of `arxiv_abstract.txt`
- **Primary category:** math.ST (Statistics Theory). math.ST and stat.TH are the same category on arXiv, so it lists under both.
- **Cross-lists:** eess.SY (Systems and Control; same as cs.SY) and stat.ME (Methodology)
- **Comments:** 35 pages, 4 figures, 2 tables. Long proofs and numerical checks are in the supplementary material at the end of the document.
- **MSC-class (optional, math archives only), suggested:** 93B30 (system identification); 62F10 (point estimation); 62B10 (information-theoretic statistics). Check these against your own reading before using them.
- **Licence:** you choose this on the form, for example the arXiv non-exclusive licence or CC BY 4.0. It cannot be made more restrictive later.

## What only you can supply or decide

1. **arXiv account and endorsement.** First-time submitters need an endorsement for the category. An institutional email address speeds this up. Otherwise you need a personal endorser who already publishes in math.ST.
2. **Code availability line.** The PDF still says "[repository or DOI to be added before submission]". A bracketed placeholder in a posted preprint will read as unfinished. You need either a public link (the GitHub repo is private and has no licence yet; a Zenodo DOI is another option) or a decision to drop the line. Tell me which and I will edit it.
3. **Use of AI statement.** Unchanged, as per your rule. The earlier audits flagged that it does not mention help with drafting text, proofs or figure code. The wording is your call.
4. **Date line.** The title page says "Draft 8, 17 December 2026". For a preprint you may want just the date, or no date line (arXiv stamps its own). Not changed.
5. **Affiliation, email, ORCID, keywords.** None is in the paper and none was invented. All are optional on arXiv; an ORCID can be linked to your arXiv account.
6. **A human mathematician's read.** Still recommended before posting, as the readiness audit said.
