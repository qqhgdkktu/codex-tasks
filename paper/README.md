# Rebuilding the preprint

The editable Russian text is in [text_ru.py](text_ru.py). [report.py](report.py) creates the Word file, native footnotes, native Office Math expressions, data table and threshold figure. Run from the repository root in an environment with Python 3.12, python-docx 1.2.0, ReportLab 4.4.9, Poppler and LibreOffice.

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
