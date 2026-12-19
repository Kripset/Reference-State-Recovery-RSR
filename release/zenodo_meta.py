"""Write the release metadata for Paper 1 from paper/main.tex.

Usage: python zenodo_meta.py <release_dir> <commit_hash> <commit_date>

Reads <release_dir>/paper/main.tex and writes, in <release_dir>:
  .zenodo.json   Zenodo deposit metadata (legacy deposit schema, also read by
                 the GitHub-Zenodo integration)
  CITATION.cff   Citation File Format 1.2.0
The description is the paper's abstract, copied from main.tex. No licence is
written: the licence is a proposal for the author to confirm (see README.md).
No funding, competing-interests or AI-use wording is written either.
"""
import json
import re
import sys
from pathlib import Path

TITLE = "Reference State Recovery"
VERSION = "v1"
FAMILY, GIVEN = "Igbiriki", "Nelson Dorbo"
REPO = "https://github.com/medtechNelson/RSR"
# Terms the paper itself uses (counts in main.tex, 19 Dec 2026: identif* 133,
# gauge 41, invariant 56, efficient information 17, identified set 11,
# conservation law 7, information matrix 5, equilibri* 17).
KEYWORDS = [
    "reference state recovery",
    "identification",
    "identified set",
    "gauge",
    "efficient information",
    "pooled information matrix",
    "linear stable systems",
    "equilibrium",
    "conservation laws",
    "invariants",
    "concurrent validation",
]


def abstract_text(tex: str) -> str:
    m = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", tex, re.S)
    if not m:
        sys.exit("no abstract found in main.tex")
    a = " ".join(m.group(1).split())
    # The abstract is plain prose; refuse to guess if it gains LaTeX markup.
    if re.search(r"[\\$]", a):
        sys.exit("abstract contains LaTeX markup; convert it by hand")
    return a.replace("~", " ").replace("--", "\u2013")


def main():
    rel = Path(sys.argv[1])
    commit, cdate = sys.argv[2], sys.argv[3]
    tex = (rel / "paper" / "main.tex").read_text(encoding="utf-8")
    if not re.search(r"\\title\{%s\}" % re.escape(TITLE), tex):
        sys.exit("title in main.tex differs from %r" % TITLE)
    abstract = abstract_text(tex)

    zen = {
        "title": TITLE,
        "upload_type": "publication",
        "publication_type": "preprint",
        "creators": [{"name": f"{FAMILY}, {GIVEN}"}],
        "description": "<p>" + abstract + "</p>",
        "keywords": KEYWORDS,
        "version": VERSION,
        "language": "eng",
        "access_right": "open",
        "related_identifiers": [
            {"identifier": REPO, "relation": "isSupplementedBy",
             "resource_type": "software"}
        ],
        "notes": f"Built from commit {commit} of {REPO} ({cdate}).",
    }
    (rel / ".zenodo.json").write_text(
        json.dumps(zen, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    def q(s):  # YAML double-quoted scalar
        return '"' + s.replace("\\", "\\\\").replace('"', '\\"') + '"'

    cff = [
        "cff-version: 1.2.0",
        'message: "If you use this work, please cite it as below."',
        f"title: {q(TITLE)}",
        "type: software",
        "authors:",
        f"  - family-names: {q(FAMILY)}",
        f"    given-names: {q(GIVEN)}",
        f"version: {q(VERSION)}",
        f"repository-code: {q(REPO)}",
        f"commit: {q(commit)}",
        f"abstract: {q(abstract)}",
        "keywords:",
        *[f"  - {q(k)}" for k in KEYWORDS],
        "preferred-citation:",
        "  type: unpublished",
        f"  title: {q(TITLE)}",
        "  authors:",
        f"    - family-names: {q(FAMILY)}",
        f"      given-names: {q(GIVEN)}",
        '  notes: "Preprint, Version 1"',
    ]
    (rel / "CITATION.cff").write_text("\n".join(cff) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
