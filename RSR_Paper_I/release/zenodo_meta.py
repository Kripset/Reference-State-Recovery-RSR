"""Write the release metadata for Paper 1 from paper/main.tex.

Usage: python zenodo_meta.py <release_dir> <commit_hash> <commit_date>

Reads <release_dir>/paper/main.tex and writes, in <release_dir>:
  .zenodo.json   Zenodo deposit metadata (legacy deposit schema, also read by
                 the GitHub-Zenodo integration)
  CITATION.cff   Citation File Format 1.2.0
The description is the paper's abstract, copied from main.tex. Licences (Nelson, 24 Dec 2026): CC BY 4.0
for the paper, Apache-2.0 for the code. A Zenodo record carries one licence, so the record is CC BY 4.0 and
the description says that the code zip is Apache-2.0. CITATION.cff gives Apache-2.0 for the code and
CC BY 4.0 for the paper (preferred-citation).
No funding, competing-interests or AI-use wording is written either.
"""
import json
import re
import sys
from pathlib import Path

TITLE = "Reference State Recovery: Identifying an Unobserved Counterfactual Equilibrium"
import os
VERSION = os.environ.get("VERSION", "v2")
FAMILY, GIVEN = "Igbiriki", "Nelson Dorbo"
REPO = "https://github.com/Kripset/Reference-State-Recovery-RSR"
# Added to the Zenodo description after the abstract (Nelson, 24 Dec 2026):
# version and status, the planned companion paper, and where the checks are.
EXTRA = [
    "Version {n}. Preprint; pure theory, with no real data.",
    "A companion paper applying these results to the recovery of human baselines is planned.",
    "Numerical checks: the Python scripts in checks/ of {repo}, at the commit named below, reproduce the numbers in Section S2 of the paper.",
    "Files: the paper as one PDF, with its supplementary material after the references, and one zip of the check scripts and the build code (checks/, release/). Licences: the paper is CC BY 4.0; the code in the zip is Apache-2.0 (APACHE-LICENSE and NOTICE in the zip).",
]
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
    # Inline math the abstract is known to use, written as plain text.
    for tex_, txt in ((r"$\Delta=UF$", "\u0394 = UF"), (r"$U$", "U"), (r"$F$", "F")):
        a = a.replace(tex_, txt)
    # Anything else is left for a person to convert rather than guessed.
    if re.search(r"[\\$]", a):
        sys.exit("abstract contains LaTeX markup; convert it by hand")
    return a.replace("~", " ").replace("--", "\u2013")


def main():
    rel = Path(sys.argv[1])
    commit, cdate = sys.argv[2], sys.argv[3]
    tex = (rel / "paper" / "main.tex").read_text(encoding="utf-8")
    m = re.search(r"\\title\{(.*?)\}\n", tex)
    if not m or " ".join(m.group(1).replace("\\\\", " ").split()) != TITLE:
        sys.exit("title in main.tex differs from %r" % TITLE)
    abstract = abstract_text(tex)

    zen = {
        "title": TITLE,
        "upload_type": "publication",
        "publication_type": "preprint",
        "creators": [{"name": f"{FAMILY}, {GIVEN}"}],
        "description": "<p>" + abstract + "</p>" + "".join(
            "<p>" + e.format(n=VERSION.lstrip("v"), repo=REPO) + "</p>" for e in EXTRA),
        "keywords": KEYWORDS,
        "version": VERSION,
        "language": "eng",
        "access_right": "open",
        "license": "cc-by-4.0",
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
        # One licence per part: a CFF list would mean either licence for everything.
        'license: "Apache-2.0"',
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
        '  license: "CC-BY-4.0"',
        f'  notes: "Preprint, Version {VERSION.lstrip("v")}"',
    ]
    (rel / "CITATION.cff").write_text("\n".join(cff) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
