"""Make a copy of main.tex for pandoc with cross-references already resolved.

Usage: python resolve_refs.py <main.tex> <main.aux> <out.tex>

pandoc numbers theorems, figures and sections with its own counters, which do
not match the PDF (it would print "Theorem 42" for Theorem 9.1). This script
replaces every \\ref{label} by the number LaTeX wrote to main.aux, and drops
", page~\\pageref{label}" (page numbers mean nothing in Markdown or Word).
Only the pandoc input is changed; the paper source is not touched.
"""
import re
import sys


def read_labels(aux_text):
    labels = {}
    for m in re.finditer(r"\\newlabel\{([^}]*)\}\{\{([^}]*)\}", aux_text):
        labels[m.group(1)] = m.group(2)
    return labels


def main():
    tex = open(sys.argv[1], encoding="utf-8").read()
    labels = read_labels(open(sys.argv[2], encoding="utf-8").read())
    tex = re.sub(r",?\s*page~?\\pageref\{[^}]*\}", "", tex)
    # pandoc sets plain-style theorem bodies in italics and then writes an
    # \emph inside them as broken nested emphasis ("**Gauge.* ..."). Upright
    # bodies avoid that; the item labels keep their italics.
    i = tex.index("\\newtheorem{theorem}")
    tex = tex[:i] + "\\theoremstyle{definition}\n" + tex[i:]
    missing = set()

    def sub(m):
        lab = m.group(1)
        if lab not in labels or not labels[lab]:
            missing.add(lab)
            return "??"
        return labels[lab]

    tex = re.sub(r"\\ref\{([^}]*)\}", sub, tex)
    if missing:
        sys.exit("unresolved labels: " + ", ".join(sorted(missing)))
    open(sys.argv[3], "w", encoding="utf-8").write(tex)


if __name__ == "__main__":
    main()
