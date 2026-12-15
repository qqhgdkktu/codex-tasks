# Rational Diophantine septuples through a fixed triple

**Can one rational Diophantine triple belong to infinitely many septuples?** We reduce this to the rational points of one explicit surface of general type. Under the non-density hypothesis of Theorem 1 the answer is no for every fixed triple. For S3457, Theorem 2 gives stronger size bounds without that hypothesis. Neither result decides whether a rational Diophantine 7-tuple exists.

Mikita Aharodni, 15 December 2026. Research note for technical review.

[English paper](triple.pdf) · [LaTeX](triple.tex) · [Краткое изложение на русском](Triple-RU.pdf) · [Word](Triple-RU.docx?raw=1) · [Verification log](logs/verification.txt) · [Eleven Lean statements](Fibres.lean) · [Separate Cassels–Tate calculation](../sixteen3457/)

## What is proved

Fix a rational Diophantine triple of distinct nonzero numbers a, b and c. Each pairwise product plus one is a rational square. Signs are arbitrary and a zero square is allowed. Set $C=abc$ and take $E$ and its double cover construction from [page 2](triple.pdf#page=2).

$$
E: y^2=(x+ab)(x+bc)(x+ca),\qquad w^2=C^2+x(A)x(B),\quad A,B\in E.
$$

* **Geometric reduction.** If the triple lies in infinitely many irregular quintuples, their lifts are Zariski dense on the smooth projective model of this surface. On any proper closed subset there are only finitely many of the indicated lifts. The proof treats the ordinary and nodal cases separately.
* **Conditional finiteness.** If the rational points of that surface are not Zariski dense, only finitely many rational Diophantine septuples contain the triple. With a pair of product −1, even sextuples through that triple are then finite. The exceptional set is not computed.
* **Numerical theorem.** A seventh entry $N/d$ for [S3457](../unbounded/S3457.csv), in lowest terms with $d>0$, would satisfy both inequalities below, independently of any recent OpenAI theorem.

$$
\log_{10}|N|>2.476\cdot10^{10446},\qquad \log_{10}d>2.515\cdot10^{10446}.
$$

The [earlier orbit sieve](../torsion3457/) is an input. An auxiliary function from a space of dimension 31,952 controls approximation to zero. The proof bounds a nonzero minor and its conjugate product without computing a matrix of that size. The count 31,952 is a dimension, not a count of candidate numbers tested.

## Relationship to the literature

[Dujella's Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9) asks about existence. The [order-three construction of Dujella, Kazalicki, Mikić and Szikszai](https://arxiv.org/pdf/1507.00569#page=14) explains why repeated translation can stop at six. The [regular-fifth translation criterion](https://rstation.ai/problems/diophantine_septuple/papers/40) describes the two regular neighbours of a typical vertex. The present argument studies curves supporting pairs outside those translations. See [the precise role of the OpenAI manuscripts](SOURCES.md) for the non-density input, the missing height constant and the limits of the Lean comparison.

## Reproduction

Run in this directory with Python 3.10 or later and Lean 4.36.0. No external Python package is required for verification. The optional gmpy2 module speeds up the earlier sieve.

~~~sh
shasum -a 256 -c SHA256SUMS
sh verify.sh
~~~

Set `PYTHON` or `LEAN` to an executable path if needed. Keep the adjacent directories [torsion3457](../torsion3457/) and [unbounded](../unbounded/) in place. The command replays 1,511 lifting steps and 6,904 tests, checks the [height certificate](height_certificate.py), [constants and input sextuple](check.py), then runs [Fibres.lean](Fibres.lean) with transitive axiom reports. The Lean statements cover polynomial identities, arithmetic implications and small counting steps. They use only standard axioms as recorded in the log. The geometry, analytic estimates and external number theory require the written arguments.

Build the paper with `tectonic triple.tex`. Run `python3 build_ru.py` with python-docx 1.2.0 for the editable Russian companion. Its PDF is an export from LibreOffice.

AI tools assisted with derivation, writing and separate checks of the case analysis and constants. The note has not been externally peer-reviewed.

## По-русски

[Русский текст](Triple-RU.pdf) и [редактируемая версия](Triple-RU.docx?raw=1) разделяют условный вывод о конечности и доказанные оценки размера. Для S3457 открыты и вопрос о седьмом числе, и [спаривание следующего уровня](../sixteen3457/#по-русски).
