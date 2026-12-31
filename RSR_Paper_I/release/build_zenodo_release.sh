#!/usr/bin/env bash
# Build the Zenodo release of Paper 1 from one commit of this repository.
#
# Usage: [VERSION=v2] [SKIP_SLOW=1] RSR_Paper_I/release/build_zenodo_release.sh [COMMIT] [UPLOAD_DIR]
#   VERSION     release label (default v2); sets the folder and file names
#   COMMIT      commit or branch to build from (default: origin/main)
#   SKIP_SLOW   set to 1 to skip checks_rebuild.py (about 10 minutes)
#   UPLOAD_DIR  where the Zenodo upload files go (default: release/zenodo_<VERSION>_upload,
#               which is git-ignored)
#
# What it does:
#   1. Exports paper/main.tex, paper/figs and checks/ at COMMIT (git archive),
#      so uncommitted edits in the working tree never leak into the release.
#      (from RSR_Paper_I/ for commits after the 31 Dec 2026 restructure)
#   2. Stops if the Declarations section of main.tex no longer has the
#      SHA-256 recorded below. The script never edits main.tex.
#   3. Builds the PDF (pdflatex x3), runs both check scripts, converts the
#      paper to Markdown and Word with pandoc (cross-references resolved from
#      the LaTeX .aux file), writes CITATION.cff and .zenodo.json.
#   4. Writes release/zenodo_<VERSION>/ (the folder kept in git) and the upload files
#      with deterministic zips.
#
# Needs: git, pdflatex (TeX Live with latex-extra), pandoc, python3 with numpy
# and scipy.
set -euo pipefail

COMMIT_REF="${1:-origin/main}"
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(git -C "$HERE" rev-parse --show-toplevel)"
VERSION="${VERSION:-v2}"
export VERSION
UPLOAD="${2:-$HERE/zenodo_${VERSION}_upload}"
REL="$HERE/zenodo_${VERSION}"
NAME="Reference_State_Recovery_${VERSION}"

# SHA-256 of main.tex from "\section*{Declarations}" up to, not including,
# "\section*{References}". Updated 24 Dec 2026 when Nelson added the Consensus
# and Claude Code sentences to the Use of AI statement (PR 18), and again when he
# approved the new repo link in Code availability, and again on 24 Dec 2026 (20:19 UTC) when he
# expressly asked to append his own sentences (Claude checked scripts and proofs; Opus 5.5 assisted editorial formatting; author review) to the Use of AI
# statement; then at 20:39 UTC he asked that "no AI system is an author" appear once, so the older
# sentence "No AI system is listed as an author." was removed; at 21:24 UTC he approved a rewrite of the
# statement into six sentences naming Claude once. The previous values were
# 362e48084f138f34bfcc8c0850f9f6c95f7039965b45b7927411c15d3e5dba98 (one author sentence),
# 12b99228400b5030fbea258d108b8be25f2c50ab3c85fd662c22cde4b3fed0a8 (both sentences),
# 34e9926f799f61106928bd99de9f8458abe5b66c9c73d54e93ef0b8200accead (repo link),
# 3baab468d8f5a60bba5240c5b3bb6f85ca4554fac1b211fd82ef306858d7cda8 (PR 18) and
# 4db8b76dd985d99b56b1dd2d8e1f28050d93d84b1fa1ae4661851bfff0e8590b (approved 19 Dec 2026 at 02d9841).
DECL_SHA_EXPECTED="55cce823e0fcfe31bf9b98bc55943d963eda67ae31732517e73024df5bfaa20e"

cd "$REPO"
COMMIT="$(git rev-parse --verify "$COMMIT_REF^{commit}")"
COMMIT_DATE="$(git show -s --format=%cI "$COMMIT")"
export SOURCE_DATE_EPOCH="$(git show -s --format=%ct "$COMMIT")"
export FORCE_SOURCE_DATE=1 TZ=UTC
echo "Building from $COMMIT ($COMMIT_DATE)"

WORK="$(mktemp -d)"
trap 'rm -rf "$WORK"' EXIT
mkdir -p "$WORK/src"
# Since 31 Dec 2026 Paper 1 lives in RSR_Paper_I/; older commits have it at the top level.
if git cat-file -e "$COMMIT:RSR_Paper_I/paper/main.tex" 2>/dev/null; then P="RSR_Paper_I/"; else P=""; fi
git archive "$COMMIT" "${P}paper/main.tex" "${P}paper/figs" "${P}checks" APACHE-LICENSE LICENSE-CC-BY-4.0.txt NOTICE | tar -x -C "$WORK/src"
if [ -n "$P" ]; then mv "$WORK/src/RSR_Paper_I/paper" "$WORK/src/RSR_Paper_I/checks" "$WORK/src/"; rmdir "$WORK/src/RSR_Paper_I"; fi

# 2. Declarations guard
DECL_SHA="$(python3 - "$WORK/src/paper/main.tex" <<'PY'
import hashlib, sys
t = open(sys.argv[1], "rb").read()
s = t.index(b"\\section*{Declarations}"); e = t.index(b"\\section*{References}")
print(hashlib.sha256(t[s:e]).hexdigest())
PY
)"
if [ "$DECL_SHA" != "$DECL_SHA_EXPECTED" ]; then
  echo "STOP: the Declarations section differs from the approved text." >&2
  echo "  expected $DECL_SHA_EXPECTED" >&2
  echo "  found    $DECL_SHA" >&2
  echo "Only the author can approve a change there. If he has, update DECL_SHA_EXPECTED." >&2
  exit 1
fi
TEX_SHA="$(sha256sum "$WORK/src/paper/main.tex" | cut -d' ' -f1)"
echo "Declarations unchanged ($DECL_SHA)"

# 3a. PDF
mkdir -p "$WORK/build"
cp -r "$WORK/src/paper/main.tex" "$WORK/src/paper/figs" "$WORK/build/"
( cd "$WORK/build"
  for i in 1 2 3; do pdflatex -interaction=nonstopmode -halt-on-error main.tex > "pdflatex_$i.log" 2>&1 \
    || { tail -40 "pdflatex_$i.log"; exit 1; }; done )
PAGES="$(python3 -c "import re,sys;print(re.findall(r'Output written on main.pdf \((\d+) pages',open(sys.argv[1],errors='ignore').read())[-1])" "$WORK/build/main.log")"
UNDEF="$(grep -c 'undefined' "$WORK/build/main.log" || true)"
OVERFULL="$(grep -c '^Overfull' "$WORK/build/main.log" || true)"
echo "PDF: $PAGES pages, $OVERFULL overfull boxes, $UNDEF 'undefined' lines in log"

# 3b. Checks (run in the exported copy so they read the exported main.tex)
( cd "$WORK/src/checks"
  python3 checks_paper1.py > "$WORK/checks_paper1.stdout" 2>&1
  python3 checks_audit8b.py > "$WORK/checks_audit8b.stdout" 2>&1
  python3 checks_diagrams.py > "$WORK/checks_diagrams.stdout" 2>&1
  if [ "${SKIP_SLOW:-0}" != "1" ]; then python3 checks_rebuild.py > "$WORK/checks_rebuild.stdout" 2>&1; fi )
CHECK_SUMMARY="$(python3 - "$WORK/src/checks/checks_audit8b.json" <<'PY'
import json, sys
d = json.load(open(sys.argv[1]))
items = d if isinstance(d, list) else list(d.values())
flags = [v.get("pass", v.get("ok")) for v in items if isinstance(v, dict)]
flags = [f for f in flags if isinstance(f, bool)]
print(f"{sum(flags)} of {len(flags)} audit regression checks pass" if flags else "see checks_audit8b.json")
PY
)"
echo "Checks: $CHECK_SUMMARY"
SAME=""
CHECK_FILES="checks_paper1.json checks_audit8b.json checks_diagrams.json"
[ "${SKIP_SLOW:-0}" != "1" ] && CHECK_FILES="$CHECK_FILES checks_rebuild.json"
for f in $CHECK_FILES; do
  if git show "$COMMIT:${P}checks/$f" | cmp -s - "$WORK/src/checks/$f"; then SAME="$SAME $f identical to the committed copy;"
  else SAME="$SAME $f DIFFERS from the committed copy;"; fi
done
echo "Outputs:$SAME"

# 3c. Markdown and Word
python3 "$HERE/resolve_refs.py" "$WORK/build/main.tex" "$WORK/build/main.aux" "$WORK/build/main_pandoc.tex"
( cd "$WORK/build"
  pandoc main_pandoc.tex -s -f latex -t markdown --wrap=none -o raw.md
  python3 "$HERE/fix_md.py" raw.md main.aux "$NAME.md"
  # Word is made from the numbered Markdown so both carry the PDF's numbers.
  pandoc "$NAME.md" -s -f markdown -t docx --resource-path=. -o "$NAME.docx" )

# 4a. Release folder kept in git
rm -rf "$REL"; mkdir -p "$REL"
cp -r "$WORK/src/paper" "$WORK/src/checks" "$REL/"
cp "$WORK/src/APACHE-LICENSE" "$WORK/src/LICENSE-CC-BY-4.0.txt" "$WORK/src/NOTICE" "$REL/"
python3 "$HERE/zenodo_meta.py" "$REL" "$COMMIT" "$COMMIT_DATE"
sed -e "s/@@COMMIT@@/$COMMIT/g" -e "s/@@COMMIT_DATE@@/$COMMIT_DATE/g" \
  "$HERE/README_release_template.md" > "$REL/README.md"

PYV="$(python3 -c 'import sys,numpy,scipy;print(f"Python {sys.version.split()[0]}, numpy {numpy.__version__}, scipy {scipy.__version__}")')"
TEXV="$(pdflatex --version | head -1)"
PANV="$(pandoc --version | head -1)"
cat > "$REL/RELEASE_NOTES.md" <<EOF
# Release notes: Reference State Recovery: Identifying an Unobserved Counterfactual Equilibrium, Version ${VERSION#v}

- Source commit: \`$COMMIT\` ($COMMIT_DATE) of https://github.com/Kripset/Reference-State-Recovery-RSR
- SHA-256 of paper/main.tex: \`$TEX_SHA\`
- SHA-256 of the Declarations section (from \`\\section*{Declarations}\` to \`\\section*{References}\`): \`$DECL_SHA\`, unchanged from the approved text
- PDF: pdflatex x3, $PAGES pages, $OVERFULL overfull boxes
- Checks: $CHECK_SUMMARY; the JSON files were regenerated for this release:$SAME
- Tools: $TEXV; $PANV; $PYV
- Markdown and Word were made with pandoc from a copy of main.tex in which each \\ref was replaced by the number in the PDF and ", page N" pointers to the supplement were dropped; theorem, section, figure and table numbers were then set to the PDF's (release/fix_md.py), and Word was made from that Markdown. The paper source itself is not changed. The PDF is the version of record; equations in the Word file are native Word equations and may need a look.
- Rebuild: \`release/build_zenodo_release.sh <commit>\`. A later commit gives a different hash here and different file hashes.
EOF
( cd "$REL" && find . -type f ! -name MANIFEST.sha256 | LC_ALL=C sort | xargs sha256sum > MANIFEST.sha256 )

# 4b. Upload files. Zenodo layout (Nelson, 24 Dec 2026): one record holding two files, the paper as one
# PDF with its supplement, and one zip of the checks and the code. The other formats go beside it.
rm -rf "$UPLOAD"; mkdir -p "$UPLOAD/zenodo_record" "$UPLOAD/other_formats"
cp "$WORK/build/main.pdf" "$UPLOAD/zenodo_record/$NAME.pdf"
mkdir -p "$WORK/code"
cp -r "$WORK/src/checks" "$WORK/code/"
mkdir -p "$WORK/code/release"
cp "$HERE/build_zenodo_release.sh" "$HERE/detzip.py" "$HERE/fix_md.py" "$HERE/resolve_refs.py" "$HERE/zenodo_meta.py" \
   "$HERE/README_release_template.md" "$WORK/code/release/"
cp "$REL/README.md" "$REL/RELEASE_NOTES.md" "$REL/CITATION.cff" "$REL/.zenodo.json" \
   "$REL/APACHE-LICENSE" "$REL/LICENSE-CC-BY-4.0.txt" "$REL/NOTICE" "$WORK/code/"
python3 "$HERE/detzip.py" "$UPLOAD/zenodo_record/${NAME}_checks_and_code.zip" "$SOURCE_DATE_EPOCH" "$WORK/code" "${NAME}_checks_and_code"
cp "$WORK/build/$NAME.md" "$WORK/build/$NAME.docx" "$UPLOAD/other_formats/"
mkdir -p "$WORK/latex"; cp -r "$WORK/src/paper/main.tex" "$WORK/src/paper/figs" "$WORK/latex/"
python3 "$HERE/detzip.py" "$UPLOAD/other_formats/${NAME}_latex_source.zip" "$SOURCE_DATE_EPOCH" "$WORK/latex" "${NAME}_latex_source"
( cd "$WORK/latex" && tar --sort=name --mtime="@$SOURCE_DATE_EPOCH" --owner=0 --group=0 --numeric-owner \
    -cf - main.tex figs | gzip -n > "$UPLOAD/other_formats/${NAME}_arxiv_source.tar.gz" )
python3 "$HERE/detzip.py" "$UPLOAD/other_formats/${NAME}_release.zip" "$SOURCE_DATE_EPOCH" "$REL" "${NAME}_release"
mkdir -p "$WORK/all/figs"
cp "$UPLOAD/zenodo_record/$NAME.pdf" "$UPLOAD/other_formats/$NAME.md" "$UPLOAD/other_formats/$NAME.docx" \
   "$UPLOAD/other_formats/${NAME}_latex_source.zip" "$WORK/all/"
cp "$WORK/src/paper/figs/"* "$WORK/all/figs/"   # so the Markdown's image links work
cp -r "$REL" "$WORK/all/release"
python3 "$HERE/detzip.py" "$UPLOAD/other_formats/${NAME}_all.zip" "$SOURCE_DATE_EPOCH" "$WORK/all" "${NAME}_all"
( cd "$UPLOAD" && LC_ALL=C find . -type f ! -name SHA256SUMS.txt | LC_ALL=C sort | xargs sha256sum > SHA256SUMS.txt )

echo "Release folder: $REL"
echo "Upload files:   $UPLOAD"
ls -lR "$UPLOAD"
