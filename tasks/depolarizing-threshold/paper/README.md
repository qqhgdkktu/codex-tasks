# Rebuilding the C11 preprints

The 16 December [four-use](four-use.tex) and [five-use](five-use.tex) manuscripts are standalone LaTeX sources. Run `tectonic --outdir build paper/four-use.tex` and `tectonic --outdir build paper/five-use.tex` after creating `build` in the C11 task directory. The corresponding files in `reports` use the suffix `-en.pdf`. The [verification guide](../BLOCK-AUDIT.md) is separate from typesetting.

The [Russian technical appendices](appendices-ru.tex) use XeTeX, Babel with Russian hyphenation, and either Times New Roman or Liberation Serif. From the task directory, run `tectonic --outdir build paper/appendices-ru.tex`. The reference run used Tectonic 0.17.0 with Times New Roman. Font differences can change line and page breaks. The PDF in [reports](../reports/appendices-ru.pdf) has 34 pages. For each of the three manuscripts, compare the rendered equations and text. Build timestamps can change PDF hashes.

## Earlier papers

The editable Russian text is in [text_ru.py](text_ru.py). [report.py](report.py) creates the Word file, native footnotes, native Office Math expressions, data table and threshold figure. Run from `tasks/depolarizing-threshold/` in an environment with Python 3.12, python-docx 1.2.0, ReportLab 4.4.9, Poppler and LibreOffice.

~~~sh
python -m pip install python-docx==1.2.0 reportlab==4.4.9
mkdir -p build
TNR="/path/to/Times New Roman.ttf" python paper/report.py build
soffice --headless --convert-to pdf --outdir build build/depolarizing-threshold.docx
pdftoppm -r 110 -png build/depolarizing-threshold.pdf build/page
~~~

Set TNR to an installed Times New Roman font for the figure. The macOS supplemental-font location is the default. The Word styles also use Times New Roman. Font substitution or a different LibreOffice version can change line and page breaks. The distributed PDF was rendered from the distributed Word document. Inspect pagination, equations, source links and notes after rebuilding. Document creation times and PDF object identifiers are not reproducible hashes.

The English appendices are standalone Markdown with mathematics. Start with [the spectral lemma](../notes/spectrum.md) and [the transfer to finite length](../notes/finite.md).

The English paper by Mikita Aharodni is typeset from [preprint.tex](preprint.tex). Both layouts use A4 with a single 160 mm text column. Compile the English version with Tectonic, or run a standard LaTeX distribution until references stabilize.

~~~sh
mkdir -p build
tectonic --outdir build paper/preprint.tex
cp build/preprint.pdf build/depolarizing-threshold-en.pdf
~~~

## Three-use parity threshold, 14 December

The follow-up manuscript is [parity.tex](parity.tex), with [repetition.tex](repetition.tex) included in the same directory. The Russian text is [parity_ru.py](parity_ru.py). The documents use the same page setup and dependencies as above.

~~~sh
mkdir -p build
tectonic --outdir build paper/parity.tex
cp build/parity.pdf build/three-use-parity-en.pdf
python paper/report.py build --parity
soffice --headless --convert-to pdf --outdir build build/three-use-parity.docx
~~~

The editable Word file contains 27 numbered Office Math equations, two data tables and 19 native reference notes. For the calculation, see the [reproduction commands](../README.md#reproduction) and [certificate inventory](../PARITY-AUDIT.md).

## The full three-use result, 14 December

[unrestricted.tex](unrestricted.tex) includes the real singular value reduction in [chamber.tex](chamber.tex). The proof uses the preceding paper for the two poles. The Russian source is [unrestricted_ru.py](unrestricted_ru.py). The editable version contains 27 numbered Office Math equations and 14 native notes. The [verification record](../COVER-AUDIT.md) links the two calculations and their logs.

~~~sh
mkdir -p build
tectonic --outdir build paper/unrestricted.tex
cp build/unrestricted.pdf build/three-use-threshold-en.pdf
python paper/report.py build --unrestricted
soffice --headless --convert-to pdf --outdir build build/three-use-threshold.docx
~~~

## Shorter Dicke blocks, 15 December

The English [entry point](dicke.tex) includes the [opening section](dicke-results.tex). The [Russian source](dicke-ru.md) and [Word generator](dicke_ru.py) produce the editable companion. The [verification guide](../DICKE-AUDIT.md#rebuilding-the-papers) gives the build versions, commands and scope. The [standalone archive](../reports/dicke-blocks-reproducible.zip?raw=true) contains the manuscripts, programs and original transcripts.
