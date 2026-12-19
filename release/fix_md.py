"""Put the PDF's numbers into pandoc's Markdown.

Usage: python fix_md.py <in.md> <main.aux> <out.md>

pandoc numbers theorem-like blocks with one running counter (Theorem 42 for
the PDF's Theorem 9.1) and leaves headings, figures and tables unnumbered.
This script sets, from main.aux and the document order:
  - "**Theorem N**" etc. after "::: {#label .kind}" to the number in the PDF;
  - section and subsection headings to "N Title" and "N.M Title" (headings
    marked .unnumbered are left alone);
  - figure captions to "Figure N: ..." and table captions to "Table N: ...".
"""
import re
import sys


def main():
    md = open(sys.argv[1], encoding="utf-8").read().split("\n")
    aux = open(sys.argv[2], encoding="utf-8").read()
    labels = {m.group(1): m.group(2) for m in
              re.finditer(r"\\newlabel\{([^}]*)\}\{\{([^}]*)\}", aux)}
    sec = sub = fig = tab = 0
    pending = None
    out = []
    for line in md:
        m = re.match(r"^::: \{#([^ }]+) \.\w+", line)
        if m:
            pending = m.group(1)
            out.append(line)
            continue
        if pending:
            n = labels.get(pending)
            hm = re.match(r"^\*\*([A-Z][a-z]+) [0-9A-Z.]+\*\*", line)
            if hm and n:
                line = re.sub(r"^\*\*([A-Z][a-z]+) [0-9A-Z.]+\*\*",
                              "**%s %s**" % (hm.group(1), n), line, count=1)
            pending = None
        h = re.match(r"^(#{1,2}) (.*)$", line)
        if h and ".unnumbered" not in line:
            if len(h.group(1)) == 1:
                sec += 1
                sub = 0
                line = "# %d %s" % (sec, h.group(2))
            else:
                sub += 1
                line = "## %d.%d %s" % (sec, sub, h.group(2))
        if line.startswith("![") and "){#fig:" in line:
            fig += 1
            lab = re.search(r"\)\{#(fig:[^ }]+)", line).group(1)
            line = "![Figure %s: %s" % (labels.get(lab, fig), line[2:])
        if re.match(r"^  : \S", line):
            tab += 1
            line = "  : Table %d: %s" % (tab, line[4:])
        out.append(line)
    open(sys.argv[3], "w", encoding="utf-8").write("\n".join(out))


if __name__ == "__main__":
    main()
