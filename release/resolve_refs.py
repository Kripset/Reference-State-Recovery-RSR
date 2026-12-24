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

    # Equation numbers. pandoc drops the number of a numbered display and
    # leaves \eqref as a dead link, so give every equation environment the
    # number LaTeX gives it (\tag), checked against main.aux where it has a
    # label, and write each \eqref as "(N)". The supplement restarts the
    # counter with an "S" prefix.
    reset = tex.find("\\setcounter{equation}{0}")
    out, pos, n, n_s = [], 0, 0, 0
    for m in re.finditer(r"\\begin\{equation\}(.*?)\\end\{equation\}", tex, re.S):
        body = m.group(1)
        if reset != -1 and m.start() > reset:
            n_s += 1
            num = "S%d" % n_s
        else:
            n += 1
            num = str(n)
        lm = re.search(r"\\label\{([^}]*)\}", body)
        if lm:
            if labels.get(lm.group(1)) != num:
                sys.exit("equation counter mismatch at %s: aux %s, counted %s"
                         % (lm.group(1), labels.get(lm.group(1)), num))
            body = body.replace(lm.group(0), "")
        out.append(tex[pos:m.start()])
        out.append("\\begin{equation}" + body.rstrip() + "\\tag{%s}\\end{equation}" % num)
        pos = m.end()
    out.append(tex[pos:])
    tex = "".join(out)
    tex = re.sub(r"\\eqref\{([^}]*)\}", lambda m: "(" + sub(m) + ")", tex)
    # The Word converter (texmath) cannot read \Bigl/\Bigr; \bigl/\bigr are
    # the nearest sizes it can.
    tex = tex.replace("\\Bigl", "\\bigl").replace("\\Bigr", "\\bigr")

    tex = re.sub(r"\\ref\{([^}]*)\}", sub, tex)
    if missing:
        sys.exit("unresolved labels: " + ", ".join(sorted(missing)))
    open(sys.argv[3], "w", encoding="utf-8").write(tex)


if __name__ == "__main__":
    main()
