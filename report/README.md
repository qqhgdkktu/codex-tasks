# Papers on rational Diophantine septuples

**Mikita Aharodni** · 14 December 2026 · [Verification](../AUDIT.md) · [На русском](#дополнения-на-русском)

This index covers the seven papers on Konavle and rank obstructions. The [eight papers on extensions](../README.md#extensions-of-rational-diophantine-tuples) include the 66 exclusions and the open case S3457.

## Two principal results

1. [*Rational points on the Konavle curve of almost Diophantine septuples*](../konavle/konavle-exclusion.pdf) ([LaTeX](../konavle/konavle-exclusion.tex), 11 pp.). Theorem 1 lists all 32 rational affine triples on the two square equations. Each is degenerate. The proof concerns the family of [Lasić and Claude](https://rstation.ai/problems/diophantine_septuple/papers/130/v2).
2. [*Height bounds and rank obstructions for rational Diophantine septuples*](diophantine-septuple-en.pdf) ([LaTeX](diophantine-septuple-en.tex), 18 pp.). Theorem 3 gives the rank criterion. Theorem 3A gives a dense family of forbidden ratios. The [three-page proof](prime-ratios.pdf) ([LaTeX](prime-ratios.tex)) treats the nonsquare case and the prime asymptotic independently of the finite searches.

[First edition of the rank paper](https://github.com/qqhgdkktu/diophantine-septuple/tree/d6ca864bd9a12b2b116734feed7d9228cba64646). The [Gibbs diagram](gibbs-en.svg) illustrates its distinction between 20 and 21 square pairs.

## Proof of the Konavle classification

The three arithmetic appendices establish the inputs to local division. The notes on the quartics can be read independently of those inputs.

| Part of the proof | Where to read it | Data |
|---|---|---|
| Lemmas 2–3. Basis, sieve and four disks | [Appendix A](../konavle/source/) | [Sieve](../families/), [source check](../konavle/source/verification.txt) |
| Lemma 4. Square classes | [Appendix B](../konavle/twist/) | [Class group and characters](../konavle/twist/verification.txt) |
| Lemma 5. Upper bounds for Kummer images | [Appendix C](../konavle/kummer/) | [Local images](../konavle/kummer/verification.txt) |
| Lemma 6 and §7. Local division | [Division by powers of two on four Konavle covers](konavle.pdf), §§3–6, 9 pp. · [LaTeX](konavle.tex) | [Local calculations](../families/REPRODUCE.md) |
| One quartic on 769 | [Local–global obstruction](../case769/konavle-769.pdf), Theorem 1, 5 pp. · [LaTeX](../case769/konavle-769.tex) | [Certificate and code](../case769/) |
| One quartic on 561 | [A quartic with unit leading coefficient](../case561/konavle-561.pdf), Theorem 1, 5 pp. · [LaTeX](../case561/konavle-561.tex) | [Certificate and code](../case561/) |
| Three quartics on 4096 | [Three failures of the Hasse principle](../case4096/konavle-4096.pdf), Theorem 1, 6 pp. · [LaTeX](../case4096/konavle-4096.tex) | [Certificates and code](../case4096/) |
| One quartic on 849 | [Classification, §§8–10](../konavle/konavle-exclusion.pdf#page=8), Theorem 7 | [Certificate](../konavle/certificate849.json) · [Verifier](../konavle/verify849.py) |

Theorem 2 of the division supplement uses an earlier pairing obstruction on 849 and lists five alternatives. The classification uses the calculation **before** the pairing filter. It retains word 32 on 849 and excludes it by a direct norm argument. The conditional Theorem 2 of the 4096 note is therefore unnecessary for the classification.

Standalone archives include the local certificates, Lean imports and the earlier papers used in each note. Download [769](../case769/konavle-769.zip?raw=1), [561](../case561/konavle-561.zip?raw=1) or [4096](../case4096/konavle-4096.zip?raw=1).

## Дополнения на русском

| Текст | PDF | Word | Исходник Word |
|---|---|---|---|
| Рациональные точки на кривой Konavle, краткое изложение | [7 с.](../konavle/konavle-exclusion-ru.pdf) | [Скачать](../konavle/konavle-exclusion-ru.docx?raw=1) | [Код](../konavle/build_ru.py) |
| О высоте и структуре рациональных диофантовых семёрок | [18 с.](diophantine-septuple.pdf) | [Скачать](diophantine-septuple.docx?raw=1) | [Код](build.py) |
| Накрытие 769 | [5 с.](../case769/konavle-769-ru.pdf) | [Скачать](../case769/konavle-769-ru.docx?raw=1) | [Код](../case769/build_ru.py) |
| Накрытие 561 | [5 с.](../case561/konavle-561-ru.pdf) | [Скачать](../case561/konavle-561-ru.docx?raw=1) | [Код](../case561/build_ru.py) |
| Накрытие 4096 | [6 с.](../case4096/konavle-4096-ru.pdf) | [Скачать](../case4096/konavle-4096-ru.docx?raw=1) | [Код](../case4096/build_ru.py) |

В статье о высоте разделы 4.5–4.6 английского текста соответствуют приложению Г, а раздел 6 — приложению Д. В обеих версиях предложение 5 условно. [Рисунок к примеру Гиббса](gibbs-ru.svg) показывает единственную пару, не выдержавшую проверку.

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

For the other papers use the instructions for [Konavle](../konavle/#lean-and-document-sources), [769](../case769/), [561](../case561/) and [4096](../case4096/).
The figures use [the example data](../examples/gibbs.json) and verify
the arithmetic before drawing the edges. Pagination, PDF metadata and
archive timestamps may vary with the platform and renderer. To check
the distributed files, run `shasum -a 256 -c report/SHA256SUMS`.

See the [independent audit](../AUDIT.md) and [formal scope](../formal/).
The work includes AI-assisted derivation, implementation and verification.
It has not undergone external peer review. For a version-specific citation,
use [the citation metadata](../CITATION.cff) and the full commit identifier.

## Verifying the distributed manuscripts

From the repository root, with Python 3.10 or later, run

```sh
python3 -m pip install pypdf==6.21.4 fonttools
python3 report/check_collection.py
python3 report/check_manuscripts.py
python3 konavle/check_paper.py
```

The [collection check](check_collection.py) compares the 12 PDFs with their metadata, the five Word files with the links in their PDF exports, and the three standalone archives with their source files. It also checks all five SHA-256 manifests. The [classification check](../konavle/check_paper.py) verifies the signed solutions and published coefficients.

The [main manuscript check](check_manuscripts.py) verifies the A4 page sizes, bylines, external link targets, the two
sieve moduli, the prime counts, Selmer columns and formal scope. It also recomputes Gibbs's 20 roots from the numbers in the
example, tests the failed pair, and compares the six rows of the Word
census table with the saved enumeration. These checks assume the census
file is correct. Its full regeneration is described in [height/](../height/).
