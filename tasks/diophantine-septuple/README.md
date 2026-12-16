# Does a rational Diophantine septuple exist?

**The general question remains open.** A new [computer-assisted proof for technical review](quadratic3457/quadratic.pdf) excludes S3457 and four further fixed sextuples at every height. Together with the previous 66 exclusions this covers every row of the [original table of 67](unbounded/results.csv). Earlier work rules out the Konavle family and shows that at most six of the 21 quintuples in a rational Diophantine septuple can be regular.

**Mikita Aharodni** · Research preprints, 13–16 December 2026 · [Eight studies on extensions](#extensions-of-rational-diophantine-tuples) · [Seven papers on Konavle and rank obstructions](report/) · [Verification](#verification) · [По-русски](#по-русски)

A rational Diophantine 7-tuple, or $D(1)$-septuple, consists of seven distinct nonzero rational numbers such that the product of any two different entries plus one is a rational square. All 21 pairs must satisfy

$$
1+a_i a_j=r_{ij}^{\,2},\qquad r_{ij}\in\mathbb Q,\qquad 1\le i<j\le7.
$$

Both signs are allowed and a square may vanish. See [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9) and the [FrontierMath prompt](https://epoch.ai/frontiermath/open-problems/diophantine-septuple).

## Quadratic heights and five fixed sextuples

For each of the five sextuples the only rational number satisfying all six square conditions is zero. For S3457 the two evaluations of the same expression give 22 and 56 modulo 83 if the proposed number is nonzero. The argument combines an elliptic sieve, a five-factor Jacobian of rank two and a uniform local error estimate. The exact rank of the earlier six-factor Jacobian remains unknown. The paper has not been externally reviewed.

[Paper](quadratic3457/quadratic.pdf) · [Data and reproduction](quadratic3457/) · [Independent arithmetic](quadratic3457/FAMILY.md) · [Lean scope](quadratic3457/lean.log) · [По-русски](quadratic3457/RESULT-RU.md)

### Earlier papers used in the comparison

The [66 exclusions](unbounded/extensions.pdf) supply the original table and the lemma on the three fixed entries. The [orbit sieve](torsion3457/orbits.pdf) gives a lower bound for the remaining row. The [denominator theorem](density3457/density.pdf) treats the entire orbit family, including indices outside the new proof. Its density of 1/32 concerns locally admissible primes. The [16-Selmer calculation](global3457/pairing.pdf) studies a different Jacobian and is not needed for the five exclusions.

## Research in progress

**[Successive norm lifts for S3457](ray3457/).** The separate higher descent gives [156 corrected octic representatives](ideals3457/) and [two lifts of a prescribed norm](lift00/) in degree 16. The two degree-32 trials have a local obstruction. The next global pairing is still unknown.

**[Degree-512 fields and norm equations for S3457](upper3457/).** We give explicit towers for 264 fields and a rational norm criterion using thirteen. Four trial products agree at 701 finite places and at infinity but fail at 5167. No recombination of the 408 tested elements gives a target. The global Cassels–Tate pairing on the sixteen-cover remains open. [Preprint](upper3457/fields.pdf) · [Checks](upper3457/#reproduction) · [Lean 4](upper3457/Combined.lean)

**[Local signs and the 32-descent on S3457](sign3457/).** The eight local tests of the [relative-cover reduction](lift3457/) have values $0,1,0,0,0,1,0,0$. They select the locally soluble orbit with twist mask 87 among 256 possibilities. We give [twenty quadratic norm factors](fibres3457/) for the next pairing. The global value and the exact rank remain unknown. [Paper](sign3457/signals.pdf) · [Calculations](sign3457/replay.log) · [Lean 4](sign3457/Orbit.lean)

**[Point descent for quadratic divisors](point3457/).** All seven pairs from the [field sieve](divisor3457/) up to ten billion are excluded at every height. If the reduced pair represents a class outside the known subspace modulo two, its field has squarefree radicand $|d|>10^{10}$. [Proof](point3457/README.md) · [Certificates](point3457/certificates.json) · [Lean 4](point3457/Rows.lean)

**[A global Cassels–Tate pairing for S3457](global3457/).** The next pairing after the eight-descent vanishes. Of 437 retained places, 222 have negative local product. Together with the preceding descents this gives a 16-Selmer group of order 65,536. The rank remains between one and three. The [height comparison](quadratic3457/) treats the extension question separately.

[Preprint](global3457/pairing.pdf) · [LaTeX](global3457/pairing.tex) · [Local products](global3457/data/places.csv) · [Reproduction](global3457/#reproduction) · [Lean scope](global3457/Descent.lean)

**[Explicit norm lifts in seven degree-32 fields](tower3457/).** All 28 prescribed classes lift. The [norm calculation](tower3457/norms.pdf) and [signed transitions](tower3457/transport/) provide the local models for the global sum above. The product over the first 44 primes alone depends on the choice of scale.

**[Rational Diophantine septuples through a fixed triple](fixed-triple/).** If rational points on a particular surface of general type are not Zariski dense, only finitely many septuples contain the prescribed triple. Independently of this condition, a seventh entry $N/d$ for S3457 would satisfy

$$
\log_{10}|N|>2.476\cdot10^{10446},\qquad \log_{10} d>2.515\cdot10^{10446}.
$$

[Preprint](fixed-triple/triple.pdf) · [LaTeX](fixed-triple/triple.tex) · [Role of the recent OpenAI manuscripts](fixed-triple/SOURCES.md) · [Lean 4](fixed-triple/Fibres.lean) · [Run record](fixed-triple/logs/verification.txt)

**[A shifted eight-cover and intermediate norm equations for S3457](sixteen3457/).** Seven compatible models and 28 quartic representatives make the next norm equations explicit. For the 168 resulting quadrics, [all 672 coordinate sections](sixteen3457/NOTES.md#5-all-four-coordinates-are-required-for-the-retained-equations) are locally obstructed. The [degree-32 lifts](tower3457/) address this obstruction. [Proof and limitations](sixteen3457/NOTES.md) · [Seven models](sixteen3457/data/models.zip?raw=1) · [Verification](sixteen3457/logs/check.txt)

**[Denominator primes in a family of rational Diophantine sextuples](density3457/).** The local test admits a set of primes of density 1/32 for each sextuple in the family. For S3457 a stronger necessary test has density 301/55296. Every prime divisor of a rational seventh entry’s reduced denominator must be at least 47,947.

[Preprint](density3457/density.pdf) · [LaTeX](density3457/density.tex) · [Checks and Lean scope](density3457/#reproduction) · [Archive for the denominator and multinorm notes](density3457/S3457-2026-12-15.zip?raw=1)

**[Explicit lifts and a multinorm reduction for S3457](higher3457/).** Among 64 specified number fields, seven are necessary and sufficient for the four norm conditions on the shifted covering. The [global calculation](global3457/) uses all seven fields. [Argument](higher3457/NOTES.md) · [Independent checks](higher3457/logs/audit.txt)

**[An eight-descent on the genus-two Jacobian of S3457](mixed3457/).** The mixed Cassels–Tate pairing vanishes. The eight-Selmer group has order 8192. The rank remains between one and three. The [separate bound on forcing primes](mixed3457/FORCING.md) completes the local list for the orbit family, including the prime 7.

[Paper](mixed3457/mixed.pdf) · [LaTeX](mixed3457/mixed.tex) · [Audit](mixed3457/AUDIT.md) · [Lean 4](mixed3457/Mixed.lean) · [Run record](mixed3457/logs/full.txt) · [Reproduction archive](mixed3457/Mixed-reproduction.zip?raw=1) · [По-русски](mixed3457/RESULT-RU.md) · [Word](mixed3457/Mixed-RU.docx?raw=1)

**[S3457 and its last genus-two quotient](torsion3457/).** A seventh entry would have more than $10^{10446}$ decimal digits in its reduced numerator. Every integer from 1 through 130,468 would divide it. The Jacobian of the full curve has 48 or 49 independent 83-adic logarithmic directions. An extension requires 49. The earlier bounds below are retained in the order of the papers.

[Paper](torsion3457/orbits.pdf) · [Lean 4](torsion3457/Orbit.lean) · [Audit](torsion3457/AUDIT.md) · [Run record](torsion3457/logs/full.txt) · [Reproduction archive](torsion3457/S3457-reproduction.zip?raw=1) · [По-русски](torsion3457/RESULT-RU.md) · [Word](torsion3457/S3457-RU.docx?raw=1)

The [working note on product triples](affine/) gives a necessary infinite-order condition for every septuple. It studies [S3457](affine/README.md#3-the-extension-problem-for-s3457), [rational grids](affine/GRID.md) and [71 affine classes](affine/CLASSES.md). The class list includes 65 of the 66 fixed exclusions in the published papers, plus six additional examples. The earlier, separate S4133 exclusion brings the combined total to 72. [Русское изложение](affine/RESULT-RU.md) · [Verification record](affine/verification.txt)

## Extensions of rational Diophantine tuples

**Can six numbers be extended to seven?** The [table of 67 sextuples](unbounded/results.csv) gives all six fractions and the status of each case. The first argument rules out 65 sextuples. A different curve rules out S4133. Neither argument places a height limit on the seventh entry. The table preserves the original statuses. The [quadratic height preprint](quadratic3457/) treats the remaining row, [S3457](unbounded/S3457.csv).

For S3457 write a possible seventh entry as $x=N/d$ in lowest terms, with $d>0$. The [elliptic sieve](unbounded/extensions.pdf) gives $168838788833\mid N$ and $|N|>10^{4\cdot 10^{1438}}$. On the curve $C$ below, one of the two signs of the point $Q$ above $x$ must satisfy the following [divisibility condition](rank3457/descent.pdf).

$$
C\colon y^2=\prod_{i=1}^{6}(1+a_i x),\qquad [Q-(0,1)]\in 4096\,\operatorname{Jac}(C)(\mathbb Q).
$$

The factor 4096 describes a divisor class on the Jacobian. Its Mordell–Weil rank over the rationals is between one and three. Both residual two-Selmer classes lift to the four-Selmer group. The [quadratic field data](rank3457/quadratic/quadratic-descent.md) for equation (13) are used in the [subsequent calculation of the pairing](mixed3457/mixed.pdf#page=7).

**Which configurations must any septuple contain?** A regular quintuple satisfies an additional polynomial identity. Joining the two omitted entries for each regular quintuple gives a graph on seven vertices. The four-cycle and graph arguments reduce the case of seven edges to a single cycle. A 3-adic obstruction excludes that cycle. The resulting bound leads to a [common triple](core/core.pdf) with four mutually compatible irregular extensions.

| Preprint in proof order | Main result | Sources and verification |
|---|---|---|
| [An antipodal quintuple](general/antipodal.pdf) | Except for zero and the known sixth entry, any extension of this quintuple has denominator greater than $10^{872}$. | [Code](general/) · [Lean](general/General.lean) |
| [Four-cycles and irregular extensions](irregular/four-cycles.pdf) | A regular-quintuple graph containing a four-cycle has at most six edges. | [Code](irregular/) · [Lean](irregular/Irregular.lean) |
| [Regular quintuples](theta/regular-quintuples.pdf) | Seven edges are possible only for a heptagon. | [Code](theta/) · [Lean](theta/Windows.lean) |
| [A 3-adic obstruction](heptagon/heptagon.pdf) | The heptagon is impossible. At most six quintuples are regular. | [Code](heptagon/) · [Lean](heptagon/Heptagon.lean) |
| [A common triple](core/core.pdf) | For a suitable triple all four extensions are irregular. At most one pair forms a regular quintuple with the triple. | [Proof inputs](core/) · [Audit](core/AUDIT.md) · [Lean](core/Core.lean) |
| [A numerator bound](last-pair/last-pair.pdf) | Seven primes divide any possible numerator for S3457. The next paper strengthens the size bound. | [Code](last-pair/) · [Lean](last-pair/LastPair.lean) |
| [Local and global obstructions](unbounded/extensions.pdf) | This paper excludes 66 specified cases and leaves S3457 to the later height argument. | [Proof](unbounded/) · [Lean](unbounded/formal/) · [Archive](unbounded/extensions.zip?raw=1) |
| [A divisibility condition on the Jacobian](rank3457/descent.pdf) | Divisibility by 4096, a four-descent and 26 independent classes over a compositum of quadratic fields. | [Code](rank3457/) · [Audit](rank3457/AUDIT.md) · [Lean](rank3457/formal/Masks.lean) · [Archive](rank3457/descent-reproduction.zip?raw=1) |

The first six directories each link to a self-contained reproduction archive with the layout used by that paper. The final archive contains both studies of the 67 inputs and S3457, with their source files and checksums.

## Rational points on the Konavle curve

[English preprint, 11 pages](konavle/konavle-exclusion.pdf) · [LaTeX](konavle/konavle-exclusion.tex) · [Proof and certificates](konavle/) · [Related work](konavle/RELATED.md)

The [Konavle construction of Lasić and Claude](https://rstation.ai/problems/diophantine_septuple/papers/130/v2) satisfies 20 pair conditions wherever the entries are defined. The last condition leads to two simultaneous square equations. **Theorem 1** classifies all 32 rational affine triples on these equations, without a height bound. Up to independent sign changes, only four triples occur.

See also [mosaic_patch, paper 217, version 1](https://rstation.ai/problems/diophantine_septuple/papers/217/v1), which obtains the same 32 points by simultaneous descent. For a comparison, our [appendices](konavle/#companion-proofs) separate the four parameter values and give certificates for each.

| Absolute value of the parameter | Defect for the positive triple | Proof for the corresponding cover |
|---:|---|---|
| 1/2 | The fourth entry vanishes. | [561](case561/konavle-561.pdf) |
| 2 | The second entry vanishes and the last pair is undefined. | [769](case769/konavle-769.pdf) |
| 1 | The first entry vanishes. | [849, Theorem 7](konavle/konavle-exclusion.pdf#page=9) |
| 1/5 | The fifth and sixth entries both equal 85/132. | [4096](case4096/konavle-4096.pdf) |

Why is the list complete? A Mordell–Weil sieve and descent reduce every other solution to a point on one of six quartics over an octic field. Each quartic has points over every completion, but none over the field itself. The [division argument](report/konavle.pdf) uses a pairing on 849 to obtain five alternatives. The [classification](konavle/#companion-proofs) retains the sixth and excludes it directly.

This computer-assisted proof concerns the curve in paper 130 v2. The larger surface in [paper 139](https://rstation.ai/problems/diophantine_septuple/papers/139) lies outside its scope.

## Rank obstructions for quadruples

[Short proof, 3 pages](report/prime-ratios.pdf) · [Full paper, second edition, 18 pages](report/diophantine-septuple-en.pdf) · [Descent and data](obstruction/)

Consider four entries with equal outer gaps,

$$
a,\quad a+h,\quad a+qh,\quad a+(q+1)h,\qquad a,h,q\in\mathbb Q,\quad h\ne0,\quad q>1.
$$

**Theorem 3.** If the elliptic curve $y^2=x(x+1)(x+q^2)$ has rank zero over $\mathbb Q$, no Diophantine sextuple contains the pattern. For nonsquare $q$ the quadruple itself is impossible.

**Theorem 3A.** An explicit family of such nonsquare ratios is dense in $(1,\infty)$. In each fixed interval $(A,B)$ with $1<A<B$, its count up to height $X$ is asymptotic to a positive constant times $X^2/(\log X)^4$. For example, no rational $a$ and nonzero rational $t$ give a Diophantine quadruple $a,a+53t,a+58t,a+111t$. The [prime count](report/prime-ratios.pdf#page=3) uses [Green and Tao](https://doi.org/10.4007/annals.2010.171.1753).

## Finite searches

For a reduced fraction $m/n$ with $n>0$, write $H(m/n)=\max(|m|,n)$.

| Hypothesis | Result |
|---|---|
| All entries have height at most 5,000 | [72 signed sextuples](height/census-5000.txt). No set of seven satisfies even 20 of the 21 conditions. |
| Six entries have height at most 5,000 | [No seventh entry](height/README.md#extending-one-sextuple) of height at most $10^{12}$. |
| A septuple contains −1 and 1 | [At least two other entries](anchors/) must have height greater than $10^{14}$. |

## Verification

For the three papers on heights and norm lifts, run `sh verify-s3457.sh quick` or `sh verify-s3457.sh full` here. For the height comparison alone see [its verification instructions](quadratic3457/README.md).

In this collection, enter `tasks/diophantine-septuple/` first. All references to the repository root in the original reproduction instructions refer to this directory. The [original release](https://github.com/qqhgdkktu/diophantine-septuple/tree/59bbab22958ae0c933cf16f8a082bf19eed4e585) preserves the links printed in the papers. [Issue 1](https://github.com/qqhgdkktu/mathematical-proofs/issues/1) tracks the open question.

Run the following with Python 3.10 or later. The first example is [Gibbs’s almost septuple](https://dujella.github.io/ratio.html). Only the pair of entries 6 and 7 fails.

```sh
python3 check.py examples/gibbs.json                   # 20/21, exit 1
python3 check.py examples/antipodal-six.json --size 6  # 15/15, exit 0
python3 -m unittest discover -s tests -v
```

* [Konavle reproduction](konavle/#reproduction) gives the SageMath commands, pinned input and [run log](konavle/verification.txt). The [mathematical checks](konavle/review.md) identify shared inputs and independent calculations.
* The [Lean 4 proofs for the original seven papers](formal/) cover 172 distinct statements. The [final implication](konavle/Cover849.lean) assumes geometric and arithmetic inputs. The sieve, number-field computations and divisor argument are outside Lean.
* [Verification commands](AUDIT.md#verification-commands) distinguish checks of stored results from regeneration of the searches.

For the fixed sextuples and the subsequent descents, run the following in the same directory in an activated SageMath environment with Lean on the path. The publication check uses Python and pypdf. It verifies files and recorded outputs. It does not certify the proofs.

```sh
python3 report/check_extensions.py
sh unbounded/verify.sh
sh rank3457/verify.sh
sh mixed3457/verify.sh
sh density3457/verify.sh
sh higher3457/check.sh
sh fixed-triple/verify.sh
sh sixteen3457/check.sh
```

See the [extension verification record](unbounded/VERIFICATION.md), [four-descent audit](rank3457/AUDIT.md) and [eight-descent audit](mixed3457/AUDIT.md) for precise dependencies. Formal verification covers selected lemmas and finite tables. The geometric arguments and the full descents are outside Lean.

AI tools assisted with derivation, implementation and exposition. The preprints have not undergone external peer review. For citation see [metadata](CITATION.cff), the [first edition](https://github.com/qqhgdkktu/diophantine-septuple/tree/d6ca864bd9a12b2b116734feed7d9228cba64646) and the [archived Konavle proof](https://github.com/qqhgdkktu/diophantine-septuple/tree/c51e2951bc53ad42eadb353521374172e0fe5332/konavle). Dujella’s [bibliography, no. 629](https://dujella.github.io/ref.html#629), lists the earlier paper on height and rank.

## По-русски

**Существует ли рациональная диофантова семёрка?** Общий вопрос открыт. В семействе Konavle все решения дают нулевой член или совпадение двух членов. В [новом препринте](quadratic3457/RESULT-RU.md) дано доказательство непродолжимости S3457 и ещё четырёх конкретных шестёрок при любой высоте. Вместе с прежними 66 исключениями это охватывает исходную таблицу из 67 строк. Точный ранг якобиана кривой с шестью множителями не установлен. Препринт ожидает внешней проверки.

Русские изложения и дополнительные материалы сгруппированы по темам.

* **Структура семёрки.** [Пятёрка с парой произведения −1](general/RESULT-RU.md), [четырёхциклы](irregular/RESULT-RU.md), [регулярные пятёрки](theta/RESULT-RU.md), [исключение семиугольника](heptagon/RESULT-RU.md) и [общая тройка](core/RESULT-RU.md).
* **Семёрки с заданной тройкой.** [Условная конечность и оценки размера для S3457](fixed-triple/Triple-RU.pdf) · [Word](fixed-triple/Triple-RU.docx?raw=1) · [Английский препринт](fixed-triple/triple.pdf).
* **Поля степени 512.** [Явные уравнения и проверка норм](upper3457/#по-русски) · [Английский препринт](upper3457/fields.pdf). Четыре произведения проходят проверки при 701 простом числе и на вещественном месте. При 5167 все четыре дают неверный квадратный класс.
* **Переход к уровню 32.** [Восемь тестов](sign3457/#по-русски) выделили орбиту с маской 87. Найдены [20 квадратичных множителей](fibres3457/#по-русски) для следующего спаривания. Его значение остаётся неизвестным. [Препринт](sign3457/signals.pdf)
* **Поиск делителя.** [Спуск по двум сопряжённым точкам](point3457/#по-русски) исключает все семь пар из таблицы до десяти миллиардов при любой высоте. Для классов вне известного подпространства теперь $|d|>10^{10}$. [Сертификаты](point3457/certificates.json)
* **Спуск уровня 16.** [Спаривание равно нулю](global3457/#по-русски). Группа Сельмера имеет 65 536 элементов. Ранг остаётся от 1 до 3. [Препринт](global3457/pairing.pdf) · [Нормы в полях степени 32](tower3457/#по-русски) · [Сдвинутое накрытие](sixteen3457/#по-русски).
* **Знаменатели седьмого числа.** [Русское изложение](density3457/Density-RU.pdf) · [Word](density3457/Density-RU.docx?raw=1) · [Препринт](density3457/density.pdf).
* **Сведение к семи полям.** [Условие на нормы из семи полей](higher3457/RESULT-RU.md).
* **Спуск уровня 8.** [Смешанное спаривание и роль локального теста](mixed3457/RESULT-RU.md) · [Русское изложение в Word](mixed3457/Mixed-RU.docx?raw=1) · [Препринт](mixed3457/mixed.pdf).
* **Новая оценка для S3457.** [Сито и 48 направлений](torsion3457/RESULT-RU.md) · [Текст на русском в Word](torsion3457/S3457-RU.docx?raw=1) · [Препринт на английском](torsion3457/orbits.pdf).
* **Поиск седьмого числа.** [Семь простых делителей](last-pair/RESULT-RU.md), [66 исключённых шестёрок](unbounded/RESULT-RU.md) и [условие делимости в якобиане S3457](rank3457/RESULT-RU.md).

| Работа | Русский текст | Редактируемая версия |
|---|---|---|
| Рациональные точки на кривой Konavle | [Краткое изложение](konavle/konavle-exclusion-ru.pdf) | [Word](konavle/konavle-exclusion-ru.docx?raw=1) |
| О высоте и структуре рациональных диофантовых семёрок | [Вторая редакция](report/diophantine-septuple.pdf) | [Word](report/diophantine-septuple.docx?raw=1) |

[Записки о накрытиях 561, 769 и 4096](report/README.md#дополнения-на-русском) · [Исходники и границы проверки](AUDIT.md)
