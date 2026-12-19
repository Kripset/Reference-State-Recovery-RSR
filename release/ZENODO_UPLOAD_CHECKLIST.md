# Zenodo upload: what Nelson does himself

Release built from commit `0c94b42d30630b38299d3efec953d351c314d8c2` (main, 19 Dec 2026): Version 1 title page, notation pass and the "what exists, and what we add" wording (PR 6) are all in it. PDF: 39 pages. To rebuild from a later commit: `release/build_zenodo_release.sh origin/main`.

## Before you start: two decisions

1. **Licence (a proposal; nothing is set yet).** I suggest CC BY 4.0 for the paper (text, figures, PDF, Word, Markdown, LaTeX) and MIT for the code in `checks/`. CC BY is the usual open licence for preprints and matches what arXiv offers; MIT is the shortest permissive code licence. Apache-2.0 is the alternative if you want an explicit patent grant on the code. Add both in the record's Licences field if the form lets you; if not, pick CC BY 4.0 there and let the README carry the code licence (the line is drafted there, marked as proposed). Nothing in the files claims a licence until you say yes.
2. **Manual upload or GitHub link.** Use manual upload. The GitHub-Zenodo link archives the whole repository at a release tag, needs the repository to be public, and reads `.zenodo.json` from the repository root, which this branch does not do. Manual upload works now, with the repo still private.

## Steps (manual upload)

1. Sign in at https://zenodo.org (ORCID or GitHub sign-in both work; linking your ORCID puts it on the record).
2. Click **New upload**.
3. **Files.** Drag in the six files from `rsr_split/zenodo_v1/upload/`:
   - `Reference_State_Recovery_v1.pdf` (the version of record; set it as the default preview)
   - `Reference_State_Recovery_v1.docx`
   - `Reference_State_Recovery_v1.md`
   - `Reference_State_Recovery_v1_latex_source.zip`
   - `Reference_State_Recovery_v1_release.zip`
   - `Reference_State_Recovery_v1_all.zip` (optional: it holds all of the above again)
   You can leave out `SHA256SUMS.txt`; it is for your own check.
4. **Reserve DOI.** Click "Get a DOI now!" (or "Reserve DOI"). Note the DOI. Nothing is public yet.
5. **Resource type:** Publication, then Preprint.
6. **Title:** Reference State Recovery
7. **Creators:** Igbiriki, Nelson Dorbo. Add your ORCID and affiliation if you want them; neither is in the paper, so I invented none.
8. **Description:** paste the abstract. It is in `.zenodo.json` (field `description`) and in the paper.
9. **Version:** v1. **Language:** English. **Publication date:** the day you publish.
10. **Keywords:** reference state recovery; identification; identified set; gauge; efficient information; pooled information matrix; linear stable systems; equilibrium; conservation laws; invariants; concurrent validation. These are terms the paper uses; the paper itself has no keyword line, so edit freely.
11. **Licence:** your choice from decision 1.
12. **Related works (optional):** "Is supplemented by" https://github.com/medtechNelson/RSR. Leave it out while the repo is private, or the link will 404 for readers.
13. **Funding, competing interests, AI use:** leave the Zenodo fields empty. The paper's Declarations already carry them, unchanged.
14. **Save**, check the preview, then **Publish**. After publishing, the files cannot be changed; a correction means a new version (v1.1 or v2) under the same concept DOI.

## After the DOI exists (proposal only, not applied)

The paper's Code availability line now reads:

> The code for the numerical checks and the figures is available at \url{https://github.com/medtechNelson/RSR}.

Proposed wording once you have the DOI (it sits in the Declarations, so I change it only if you say yes):

> The code for the numerical checks and the figures is available at \url{https://github.com/medtechNelson/RSR} and archived at Zenodo, \url{https://doi.org/10.5281/zenodo.NNNNNNN}.

The DOI reserved in step 4 can go into the paper before you publish, but that changes the PDF, so the release must be rebuilt (and the Declarations hash in the build script updated) before upload. The simpler order is: publish v1 as built, then add the DOI line in the arXiv version.
