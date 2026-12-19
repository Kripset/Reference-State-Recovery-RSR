# Layout changes, final pass (18 Dec 2026)

Text, numbering and declarations are unchanged. Only these layout settings differ from the previous commit:

1. Section headings no longer carry a forced page-break preference (`\@secpenalty=0`). Section 8 used to start on a new page and left 40% of page 20 empty. It now starts on page 20.
2. The grey-titled boxes (route blocks, master J, assembly table) are unbreakable. Before, the "block of route k" and "Route 1" boxes split across two pages. Each box is now whole on one page.
3. Supplementary table S2: row spacing 0.82, text column 12.7 cm (was 12.1), first column 2.7 cm (was 2.9). The table is still footnotesize.

Unchanged and checked: A4, 2.5 cm margins, 11 pt body, footnotesize for tables, figure widths, float settings. Build: pdflatex x3, 0 errors, 0 overfull boxes, 0 undefined references, 35 pages. The last page holds the end of table S2 only.
