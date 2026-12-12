# Does a rational Diophantine septuple exist?

**The general question remains open.** Our computer-assisted proof excludes the Konavle family. A second result rules out infinitely many patterns of four entries, independently of their heights.

**Mikita Aharodni** · Preprints dated 14 December 2026 · [Papers and sources](report/) · [Verification](AUDIT.md) · [По-русски](#по-русски)

A rational Diophantine 7-tuple, or $D(1)$-septuple, consists of seven distinct nonzero rational numbers such that the product of any two different entries plus one is a rational square. All 21 pairs must satisfy

$$
1+a_i a_j=r_{ij}^{\,2},\qquad r_{ij}\in\mathbb Q,\qquad 1\le i<j\le7.
$$

Both signs are allowed and a square may vanish. See [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9) and the [FrontierMath prompt](https://epoch.ai/frontiermath/open-problems/diophantine-septuple).

## Rational points on the Konavle curve

[English preprint, 11 pages](konavle/konavle-exclusion.pdf) · [LaTeX](konavle/konavle-exclusion.tex) · [Proof and certificates](konavle/) · [Related work](konavle/RELATED.md)

The [Konavle construction of Lasić and Claude](https://rstation.ai/problems/diophantine_septuple/papers/130/v2) satisfies 20 pair conditions wherever the entries are defined. The last condition leads to two simultaneous square equations. **Theorem 1** classifies all 32 rational affine triples on these equations, without a height bound. Up to independent sign changes, only four triples occur.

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

Run the following from the repository root with Python 3.10 or later. The first example is [Gibbs’s almost septuple](https://dujella.github.io/ratio.html). Only the pair of entries 6 and 7 fails.

```sh
python3 check.py examples/gibbs.json                   # 20/21, exit 1
python3 check.py examples/antipodal-six.json --size 6  # 15/15, exit 0
python3 -m unittest discover -s tests -v
```

* [Konavle reproduction](konavle/#reproduction) gives the SageMath commands, pinned input and [run log](konavle/verification.txt). The [mathematical checks](konavle/review.md) identify shared inputs and independent calculations.
* [Lean 4 proofs](formal/) cover 172 distinct statements. The [final implication](konavle/Cover849.lean) assumes geometric and arithmetic inputs. The sieve, number-field computations and divisor argument are outside Lean.
* [Verification commands](AUDIT.md#verification-commands) distinguish checks of stored results from regeneration of the searches.

AI tools assisted with derivation, implementation and exposition. The preprints have not undergone external peer review. For citation see [metadata](CITATION.cff), the [first edition](https://github.com/qqhgdkktu/diophantine-septuple/tree/d6ca864bd9a12b2b116734feed7d9228cba64646) and the [archived Konavle proof](https://github.com/qqhgdkktu/diophantine-septuple/tree/c51e2951bc53ad42eadb353521374172e0fe5332/konavle). Dujella’s [bibliography, no. 629](https://dujella.github.io/ref.html#629), lists the earlier paper on height and rank.

## По-русски

**Существует ли рациональная диофантова семёрка?** В общем случае вопрос открыт. Для семейства Konavle доказано, что все решения дают нулевой член или совпадение двух членов. Отдельная теорема исключает бесконечно много конфигураций четырёх чисел без ограничения высоты.

| Работа | Русский текст | Редактируемая версия |
|---|---|---|
| Рациональные точки на кривой Konavle | [Краткое изложение](konavle/konavle-exclusion-ru.pdf) | [Word](konavle/konavle-exclusion-ru.docx?raw=1) |
| О высоте и структуре рациональных диофантовых семёрок | [Вторая редакция](report/diophantine-septuple.pdf) | [Word](report/diophantine-septuple.docx?raw=1) |

[Записки о накрытиях 561, 769 и 4096](report/README.md#дополнения-на-русском) · [Исходники и границы проверки](AUDIT.md)
