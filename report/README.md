# Height Bounds and Rank Obstructions for Rational Diophantine Septuples

**Mikita Aharodni**

*14 December 2026 • Second edition, draft for technical review*

[English PDF](diophantine-septuple-en.pdf) · [LaTeX source](diophantine-septuple-en.tex)

[Русский PDF](diophantine-septuple.pdf) · [Редактируемый Word](diophantine-septuple.docx?raw=1) · [Исходный текст и вёрстка Word](build.py)

The [classification of the rational points on the Konavle curve](../konavle/konavle-exclusion.pdf) gives a computer-assisted proof of the exclusion of this family. See [the appendices and verification](../konavle/), [русский PDF](../konavle/konavle-exclusion-ru.pdf) and [Word](../konavle/konavle-exclusion-ru.docx?raw=1). Earlier texts retain their original scope.

Five shorter papers accompany the main text.

* [Prime ratios](prime-ratios.pdf) ([source](prime-ratios.tex), 3 pages) gives the prime specialization separately.
* [Four Konavle covers](konavle.pdf) ([source](konavle.tex), 9 pages) gives the conditional sign comparison and the five necessary quartics. The [arithmetic checks](../families/REPRODUCE.md) and [coefficient file](../families/quartics.json) accompany this supplement.
* [Konavle 769](../case769/konavle-769.pdf) ([source](../case769/konavle-769.tex), 5 pages) excludes one of the five necessary quartics. [Русский PDF](../case769/konavle-769-ru.pdf) · [Word](../case769/konavle-769-ru.docx?raw=1) · [Proof and data](../case769/).
* [Konavle 561](../case561/konavle-561.pdf) ([source](../case561/konavle-561.tex), 5 pages) excludes a second quartic. [Русский PDF](../case561/konavle-561-ru.pdf) · [Word](../case561/konavle-561-ru.docx?raw=1) · [Proof and data](../case561/).
* [Konavle 4096](../case4096/konavle-4096.pdf) ([source](../case4096/konavle-4096.tex), 6 pages) excludes the remaining three quartics. Theorem 2 states the consequence for the Konavle family under the descent hypotheses, including the pairing condition on 849. [Русский PDF](../case4096/konavle-4096-ru.pdf) · [Word](../case4096/konavle-4096-ru.docx?raw=1) · [Proof and data](../case4096/).

The English paper gives the arguments in theorem order. The Russian
manuscript, *О высоте и структуре рациональных диофантовых семёрок*,
places technical details in five appendices. English §§4.5–4.6 correspond
to appendix Г and English §6 to appendix Д. In both texts Proposition 5
is conditional on specific external results. The numbering of individual equations and
sections differs. The general existence question remains open.

The [figure in English](gibbs-en.svg) and [рисунок на русском](gibbs-ru.svg)
show the 20 square pairs in [Gibbs's example](https://dujella.github.io/ratio.html).
The dashed line marks the failed pair. This illustration concerns one
example and gives no general obstruction.

## Rebuilding the papers and figures

Run the following commands at the repository root. The English PDF uses
Tectonic 0.17.0, the 11-point article class and Latin Modern fonts.
The Russian Word file uses native equations, tables, reference notes and
Times New Roman. Its PDF was exported by LibreOffice Writer 26.8.0.0.alpha0.

```sh
mkdir -p build
tectonic --outdir build report/diophantine-septuple-en.tex
tectonic --outdir build report/prime-ratios.tex
tectonic --outdir build report/konavle.tex
python3 -m pip install python-docx==1.2.0 lxml==6.1.1
python3 report/build.py build/diophantine-septuple.docx
soffice --headless --convert-to pdf --outdir build build/diophantine-septuple.docx
python3 report/figure.py
```

The Python packages above are needed only to generate the Word file.
The figures use [the example data](../examples/gibbs.json) and verify
the arithmetic before drawing the edges. Pagination, PDF metadata and
archive timestamps may vary with the platform and renderer. To check
the distributed files, run `shasum -a 256 -c report/SHA256SUMS`.

See the [independent audit](../AUDIT.md) and [formal scope](../formal/).
The work includes AI-assisted derivation, implementation and verification.
It has not undergone external peer review. For a version-specific citation,
use [the citation metadata](../CITATION.cff) and the full commit identifier.

## Verifying the distributed manuscripts

For a separate transcription check, install `pypdf` (tested with 6.21.4)
and run `python3 report/check_manuscripts.py` from the repository root.
It checks the A4 page sizes, bylines, external link targets, the two
sieve moduli, the prime counts, Selmer columns and formal scope. It also recomputes Gibbs's 20 roots from the numbers in the
example, tests the failed pair, and compares the six rows of the Word
census table with the saved enumeration. These checks assume the census
file is correct. Its full regeneration is described in [height/](../height/).
