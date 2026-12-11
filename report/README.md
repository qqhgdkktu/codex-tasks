# Russian preprint and figure

*О высоте и структуре рациональных диофантовых семёрок* (12 December 2026).
[Read the PDF](diophantine-septuple.pdf) or
[download the editable manuscript](diophantine-septuple.docx?raw=1).
The text has 14 pages in the supplied PDF. The Word file contains native
equations, tables and reference notes. For a version-specific citation,
give the title, date and full commit hash from `git rev-parse HEAD`.
No external peer review is claimed.

[Figure in Russian](gibbs-ru.svg) · [Figure in English](gibbs-en.svg).
The solid lines are the 20 square pairs in [Gibbs's example](https://dujella.github.io/ratio.html).
A dashed line marks the failed pair. The example explains the condition
in §1.1 and does not settle the existence question.

To regenerate the manuscript and the two standalone vector figures from
the repository root, use the following commands. Only the Word build needs
additional Python packages. The figures read [the example data](../examples/gibbs.json)
and check the exact arithmetic before drawing the edges.

```sh
python3 -m pip install python-docx==1.2.0 lxml==6.1.1
mkdir -p build
python3 report/build.py build/diophantine-septuple.docx
soffice --headless --convert-to pdf --outdir build build/diophantine-septuple.docx
python3 report/figure.py
```

The supplied PDF was exported by LibreOffice Writer 26.8.0.0.alpha0 with
Times New Roman available. Pagination, PDF metadata and archive timestamps
can vary with the platform and renderer. The [audit](../AUDIT.md) describes
the checks on the supplied documents. To verify the distributed files
from the repository root, run `shasum -a 256 -c report/SHA256SUMS`.
