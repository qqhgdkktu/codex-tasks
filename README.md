# Does a rational Diophantine septuple exist?

**The general existence problem for rational Diophantine 7-tuples remains open.** The [Konavle family](https://rstation.ai/problems/diophantine_septuple/papers/130/v2) cannot produce such a septuple. Our computer-assisted proof classifies all **32 rational triples** on its two square equations, with no bound on numerators or denominators. Each forces a zero member or two equal members. The preprint has not undergone external peer review.

[Theorem 1 and proof (English PDF)](konavle/konavle-exclusion.pdf) · [LaTeX](konavle/konavle-exclusion.tex) · [Кратко по-русски](konavle/konavle-exclusion-ru.pdf) · [Word](konavle/konavle-exclusion-ru.docx?raw=1) · [Proof and data](konavle/) · [Literature](konavle/RELATED.md) · [Verification](konavle/review.md) · [По-русски](#по-русски)

**A separate rank obstruction.** For infinitely many ratios $q$ in every open interval above 1, the four numbers $a,a+h,a+qh,a+(q+1)h$ cannot form even a Diophantine quadruple. The exclusion holds for every rational starting point $a$ and every rational step $h\ne0$. It places no height restriction on their entries. A hypothetical septuple need not contain four entries of this form.

[Rank obstruction preprint (PDF)](report/diophantine-septuple-en.pdf) · [LaTeX](report/diophantine-septuple-en.tex) · [Russian PDF](report/diophantine-septuple.pdf) · [Word in Russian](report/diophantine-septuple.docx?raw=1) · [Konavle supplement](report/konavle.pdf) · [Short note on prime ratios](report/prime-ratios.pdf) · [Lean 4 proofs](formal/) · [Independent checks](AUDIT.md) · [По-русски](#по-русски)

## Rational points on the Konavle curve of almost Diophantine septuples

**Mikita Aharodni** · 14 December 2026 · Research note for technical review

The missing pair in this family leads to two simultaneous rational square conditions. The only possible absolute values of the parameter are $1/2, 2, 1, 1/5$. The first three force a zero member. At the fourth, two members coincide. All signs are included. The [classification](konavle/) proves the source congruence, identifies the four square classes and bounds the global Kummer images. The six remaining quartics on covers 561, 769, 849 and 4096 have points in every completion of the octic field and none over the field itself.

[Source sieve](konavle/source/) · [Twist assignment](konavle/twist/) · [Kummer bounds](konavle/kummer/) · [849 certificate](konavle/certificate849.json) · [Lean 4](konavle/Cover849.lean) · [Reproduction](konavle/#reproduction) · [Run log](konavle/verification.txt)

[Note on 4096](case4096/) · [English PDF](case4096/konavle-4096.pdf) · [Русский PDF](case4096/konavle-4096-ru.pdf) · [Word](case4096/konavle-4096-ru.docx?raw=1) · [Certificate](case4096/certificate.json) · [SageMath checks](case4096/verification.txt) · [Lean 4](case4096/Cover4096.lean) · [Standalone archive](case4096/konavle-4096.zip?raw=1)

[Note on 561](case561/) · [English PDF](case561/konavle-561.pdf) · [Русский PDF](case561/konavle-561-ru.pdf) · [Word](case561/konavle-561-ru.docx?raw=1) · [SageMath checks](case561/verification.txt) · [Lean 4](case561/Cover561.lean) · [Standalone archive](case561/konavle-561.zip?raw=1)

[Note on 769](case769/) · [English PDF](case769/konavle-769.pdf) · [Русский PDF](case769/konavle-769-ru.pdf) · [Word](case769/konavle-769-ru.docx?raw=1) · [SageMath checks](case769/verification.txt) · [Lean 4](case769/Obstruction.lean) · [Standalone archive](case769/konavle-769.zip?raw=1)

## Height bounds and rank obstructions for rational Diophantine septuples

**Mikita Aharodni**

*14 December 2026 • Second edition, draft for technical review*

**Abstract.** We give a rank obstruction for four entries with equal outer gaps. A descent for four linear forms in primes gives an explicit dense family of forbidden ratios. Another criterion produces infinitely many maximal quadruples for each qualifying square ratio. We also enumerate the 72 signed sextuples of height at most 5,000. In the Konavle family the height of the second entry of a genuine septuple must exceed $10^{10^{115}}$. Under explicit descent hypotheses the supplement reduces a genuine Konavle specialization to a point on one of five quartics over a field of degree eight. Three subsequent notes exclude all five quartics, one each on 769 and 561 and three on 4096. The [classification](konavle/konavle-exclusion.pdf) establishes the earlier inputs and treats the additional class on 849 directly. Hypotheses in earlier notes describe their original scope.

The [first edition](https://github.com/qqhgdkktu/diophantine-septuple/tree/d6ca864bd9a12b2b116734feed7d9228cba64646) is the published baseline. The second edition and its supplements are drafts for discussion. The date above identifies the intended revision. The calculations and file checks were performed on 12 December 2026.

### Rank zero and prime values

For $q>1$, consider $E_q:y^2=x(x+1)(x+q^2)$. If $E_q$ has rank zero, no sextuple can contain the indicated four-term pattern. For nonsquare $q$ even the quadruple is impossible. The square case and its extra conditions are in [Theorem 3, §§4.1–4.3](report/diophantine-septuple-en.pdf#page=4).

Take positive primes $P,Q,R,S$ with $R=2P-Q$, $3S=2P+Q$ and residues $5,5,5,13$ modulo 24 respectively. Then $q=2P/Q$ has the required rank zero. For example $P=29$, $Q=53$, $R=5$, $S=37$ give $q=58/53$. For any fixed $1<A<B$, the number of these ratios in $(A,B)$ of height at most $X$ is asymptotic to

$$
\frac{3}{256}\left(\frac1A-\frac1B\right)
\prod_{p\ \mathrm{prime},\,p\ge5}\frac{p^2(p-3)}{(p-1)^3}
\frac{X^2}{(\log X)^4}.
$$

The [proof on page 8](report/diophantine-septuple-en.pdf#page=8) uses the linear equations theorem of [Green and Tao](https://doi.org/10.4007/annals.2010.171.1753). It counts this subfamily alone. The [finite check](obstruction/prime_patterns.py) finds 7,489 ratios over the entire half-line at $X=100000$.

### Problem and conventions

Find seven **distinct, nonzero rational numbers** for which the product of any two different entries plus one is a rational square. Equivalently, a rational $D(1)$-septuple consists of

$$
a_1,\ldots,a_7\in\mathbb{Q}\setminus\{0\},\qquad
a_i\ne a_j,\qquad 1+a_i a_j=r_{ij}^{\,2},\quad r_{ij}\in\mathbb{Q}\quad(1\le i<j\le7).
$$

All 21 pairs are required. Both signs are permitted, $r_{ij}=0$ is allowed, and there is no condition on $1+a_i^2$. We use the **Prompt** in [Epoch AI, FrontierMath, *A Rational Diophantine Septuple*](https://epoch.ai/frontiermath/open-problems/diophantine-septuple). The introductory paragraph there mentions positive entries. The prompt specifies nonzero entries. The search for seven entries has no prescribed height limit.

Write $H(A/B)=\max(|A|,B)$ in lowest terms with $B>0$. We use the multiplicative height throughout. A set has height equal to the largest height of its entries. All search cutoffs below are inclusive.

### Results and evidence

| Scope | Conclusion | Proof and reproducible data |
|---|---|---|
| All signs, $H\le 5000$ | 30,401,830 eligible rationals, 72 sextuples, no sets with 20 or 21 square pairs out of 21. | [Enumeration](height/README.md), [all sextuples](height/census-5000.txt) |
| Any six entries with $H\le 5000$ | No seventh of height at most $10^{12}$. The 72 sets form 36 classes under simultaneous negation. | [Extension argument](height/README.md#extending-one-sextuple), [36 results](height/extensions-1e12.txt) |
| A fixed pair $-1,1$ | Among 3,183,158 further entries of height at most $10^{14}$, all 2,198 compatible triples satisfy $x+y+z+xyz=0$. Four mutually compatible entries cannot occur there. | [Parametrization and sieve](anchors/), [compressed graph](anchors/edges-10000000.txt) |
| Equal outer gaps $a,a+h,a+qh,a+(q+1)h$ | For 1,146 of the 3,043 reduced ratios $q=m/n$, $1\le n<m\le100$, no such four entries can occur in a five-element set. No restriction on rational $a$ or nonzero $h$. | [Split 2-descent](obstruction/), [excluded ratios](obstruction/shapes.csv) |
| Theorem 3A | A dense family of impossible quadruples. The two descent programs certify rank zero on the 7,489 small examples. | [Prime specializations](obstruction/prime_patterns.py), [Lean implications](formal/Revision.lean) |
| Proposition 3B | For each admissible square ratio there are infinitely many quadruples, all maximal. Infinitude of the ratios themselves uses a separate analytic input. | [Square case, p. 9](report/diophantine-septuple-en.pdf#page=9) |
| Konavle classification | Exactly four positive triples, 32 with signs. No member of the family gives a genuine septuple. | [Theorem 1](konavle/konavle-exclusion.pdf), [arithmetic appendices](konavle/#companion-proofs) |
| Konavle height bound, earlier stage | Both $H(u)$ and $H(x_2)$ exceed $10^{10^{115}}$ for a hypothetical solution. At least one integer in the reduced fraction for $x_2$ would have more than $10^{115}$ decimal digits. | [Proof](families/), [initial 736 primes](families/primes.json), [six more lifts](families/dyadic.py) |
| Konavle 849 | Word 32 gives a sixth quartic. Its normalized Hilbert product is −1 with one negative symbol at norm 3. | [Theorem 7](konavle/konavle-exclusion.pdf#page=9), [verifier](konavle/verify849.py), [different scaling](konavle/independent849.py) |
| Four Konavle covers, initial reduction | All three local signs agree. The initial reduction gives five necessary quartics, one each for 561 and 769 and three for 4096. | [Proof](report/konavle.pdf), [exact coefficients](families/quartics.json), [SageMath and independent checks](families/REPRODUCE.md) |
| Konavle 769 | The quartic for word 96 has no point over its field. The global product of the normalized local symbols is −1. | [Proof](case769/konavle-769.pdf), [two computations](case769/AUDIT.md), [source](case769/konavle-769.tex) |
| Konavle 561 | The quartic for word 32 has no point over its field. In the chosen normalization the only negative local symbol occurs above 17. | [Proof](case561/konavle-561.pdf), [two computations](case561/AUDIT.md), [source](case561/konavle-561.tex) |
| Konavle 4096 | The quartics for words 80, 32 and 112 have no points over their field. The two products have signs (−, −, +) and (−, +, −) in this order. | [Proof](case4096/konavle-4096.pdf), [two computations](case4096/AUDIT.md), [source](case4096/konavle-4096.tex) |

The [original reduction](report/konavle.pdf) used a pairing filter on 849. The [present argument](konavle/konavle-exclusion.pdf#page=7) retains the sixth word and proves a direct obstruction. It uses [the verified upper spaces](konavle/kummer/) without assuming that every class in them comes from a global point. For prior exclusions and the limitations of this comparison see [related work](konavle/RELATED.md).

The restrictions on entries and on families in this table are **separate**. We have no proof that every hypothetical septuple would satisfy any of these additional hypotheses. The finite height restrictions leave arbitrarily large candidates.

## Checking a proposed solution

Use a JSON list of exactly seven integer or fraction strings. [The example file](examples/gibbs.json) is a counterexample to accepting 20 successful tests. The last pair in this [example of Gibbs](https://dujella.github.io/ratio.html) gives

$$
1+\frac{38269}{6480}\frac{196}{45}=\frac{1948081}{72900}.
$$

![Gibbs’s seven numbers form two sextuples with five common entries. Only the dashed edge between entries 6 and 7 fails.](report/gibbs-en.svg)

The reduced numerator is 5 modulo 13, a nonsquare. The independent [six-element control](examples/antipodal-six.json) includes a zero square.

```sh
python3 check.py examples/gibbs.json                  # 20/21, exit 1
python3 check.py examples/antipodal-six.json --size 6 # 15/15, exit 0
python3 check.py candidate.json                       # supply your own file
```

[check.py](check.py) lists the exact roots and failed pairs. Exit status 0 means every condition holds for the requested size, 1 means a failed square test, and 2 means invalid input. It accepts both signs and detects repeated values after fraction reduction.

## Formal scope and reproduction

[Septuple.lean](formal/Septuple.lean) defines the open proposition `Septuple.OpenProblem`. The proved statements cover the root certificate, a sextuple with a zero radicand, the Gibbs example, the impossibility of two disjoint zero pairs, and the uniqueness of a regular third entry when $x\ne\pm1$. [Konavle.lean](formal/Konavle.lean) proves that if $n\ne 0$ and the last edge is a rational square, the defining equations imply that $\Psi(u^2)$ is a square. [Revision.lean](formal/Revision.lean) adds the two binary rank implications, a reduction at 283 and the conditional sign implication. [Division.lean](formal/Division.lean) treats the ambiguity in two successive divisions. [Odd.lean](formal/Odd.lean) proves the common sign implication under the finite reduction tests. [Residual.lean](formal/Residual.lean) proves the conditional classification of the remaining classes. The [main axiom report](formal/axioms.txt) covers 97 statements. The notes on [769](case769/Obstruction.lean), [561](case561/Cover561.lean), [4096](case4096/Cover4096.lean) and [849](konavle/Cover849.lean) add 14, 11, 38 and 12 respectively, giving **172 distinct statements** in ten files. The [latest audit](konavle/lean-audit.txt) checks 104 of these. The theorem `Cover849.all_four` replaces the pairing filter on 849 with an explicit representation implication. Its geometric and arithmetic inputs are [outside the formalization](konavle/review.md#5-formal-scope-and-reproduction).

Lean does **not** certify the large searches, elliptic-curve descent, height comparison or Mordell–Weil sieve. Those arguments combine mathematical proofs with executable finite checks. The [independent implementations](independent/) check the basis, the local rank bounds, the lifting calculation and the [search for seventh entries](independent/extensions.py).

From the repository root, use Python 3.10 or later with assertions enabled, a C++17 compiler supporting unsigned 128-bit integers, and Lean 4.36.0 with its standard library. No Mathlib checkout is required.

```sh
python3 -m unittest discover -s tests -v
python3 formal/audit.py
python3 case769/check_lean.py
python3 case561/check_lean.py
python3 konavle/check_lean.py
python3 case4096/check_lean.py
python3 case4096/compare_tables.py
python3 height/check.py
python3 height/extension_tests.py
python3 anchors/check.py --edges anchors/edges-10000000.txt
python3 obstruction/check.py -v
python3 obstruction/prime_patterns.py
python3 families/test_konavle.py -v
python3 families/verify.py
python3 families/dyadic.py
python3 families/mask849.py
```

For the [complete Konavle calculation](konavle/#reproduction), use SageMath 10.10, PARI 2.17.4, a C++17 compiler and Lean 4.36.0. This verifies the digest of the external archive and reads only data from it.

```sh
mkdir -p build
curl -fL 'https://rstation.ai/api/v1/comments/BGzYAqCex9aE5i4I/attachment?revision=14' -o build/dyadic.zip
python konavle/reproduce.py build/dyadic.zip --alternate --lean
```

Individual quartic certificates can also be checked without this download. The instructions for [561](case561/README.md), [769](case769/README.md) and [4096](case4096/README.md) include optional comparisons with the source archives.

```sh
python case561/verify.py --quartics families/quartics.json
python case561/independent.py
python case561/negative.py
python case769/verify.py --quartics families/quartics.json
python case769/independent.py
python case769/negative.py
python case4096/verify.py --quartics families/quartics.json
python case4096/independent.py
python case4096/negative.py
python konavle/verify849.py
python konavle/independent849.py
python konavle/negative849.py
```

The commands above validate the stored census and graph and rerun the family sieve. **Full regeneration** of the large census, all extension searches and the graph is documented separately in [height/](height/README.md#reproduction) and [anchors/](anchors/README.md#reproduce-from-the-repository-root). The [audit](AUDIT.md) records which runs were repeated and which checks used a second implementation.

The command `python3 families/mask849.py` checks the finite tables for that label. The [optional replay](families/README.md#6-conditional-calculation-on-cover-849) reads their source data from the pinned revision of the external archive. For the four covers see the [separate reproduction guide](families/REPRODUCE.md). It distinguishes new calculations in SageMath from a replay of the supplied descent code.

## Prior work

[Dujella’s bibliography of Diophantine tuples](https://dujella.github.io/ref.html) lists the earlier search of Rathbun at [no. 536](https://dujella.github.io/ref.html#536), Lasić’s Croatian Olive construction at [no. 625](https://dujella.github.io/ref.html#625) and the earlier *Height bounds and rank obstructions* preprint at [no. 629](https://dujella.github.io/ref.html#629). For the higher descent method see [Fisher, Lemma 7.1](https://arxiv.org/abs/1509.03234) and [rStation paper 138, §4](https://rstation.ai/problems/diophantine_septuple/papers/138/v1).

* Dujella, Kazalicki, Mikić and Szikszai proved [infinitely many rational Diophantine sextuples exist](https://doi.org/10.1093/imrn/rnv376). [Dujella’s survey, §§5.1–5.2](https://dujella.github.io/ratio.html), gives completion formulas and Gibbs’s almost septuples.
* [rStation paper 9, Table 1](https://rstation.ai/problems/diophantine_septuple/papers/9) reports the all-sign census below height 2,000 and much stronger extension bounds on certain subsets. We reproduce its eight rows. Seventeen of our 36 sextuple classes lie outside both of the small-subset thresholds of its Theorems 2 and 3.
* [Croatian Olive](https://rstation.ai/problems/diophantine_septuple/papers/125) gives infinitely many almost septuples. [Paper 128](https://rstation.ai/problems/diophantine_septuple/papers/128) reports a computer-assisted exclusion of that first family. We have not rerun its entire proof. Our classification concerns [the second family, Konavle](https://rstation.ai/problems/diophantine_septuple/papers/130/v2). See also [the source-curve discussion](https://rstation.ai/r/diophantine_septuple/posts/128) and [descent on its elliptic covers](https://rstation.ai/problems/diophantine_septuple/papers/137).
* For a zero radicand see [the unit-pair discussion](https://rstation.ai/r/diophantine_septuple/posts/1), [the sextuple in paper 75, equation 15](https://rstation.ai/problems/diophantine_septuple/papers/75) and [the rank criterion in paper 153](https://rstation.ai/problems/diophantine_septuple/papers/153/v1).

The [manuscript source and figures](report/) accompany the computational files. This is a research preprint with AI-assisted derivations, programming and verification. The material makes no claim of priority or external peer review. For citation use [the metadata](CITATION.cff) and the [fixed version of the Konavle paper and its verification files](https://github.com/qqhgdkktu/diophantine-septuple/tree/c51e2951bc53ad42eadb353521374172e0fe5332/konavle). SHA-256 digests are available for the [manuscripts](report/SHA256SUMS), [Konavle classification](konavle/SHA256SUMS), [561](case561/SHA256SUMS), [769](case769/SHA256SUMS) and [4096](case4096/SHA256SUMS).

## По-русски

**Mikita Aharodni. О высоте и структуре рациональных диофантовых семёрок.**

**Существует ли рациональная диофантова семёрка?** Общего ответа пока нет. Для семейства Konavle дано доказательство невозможности без ограничения высоты. Система двух уравнений имеет ровно 32 рациональные тройки с учётом знаков. Возможны лишь четыре значения модуля параметра. В каждом случае среди семи членов есть ноль или совпадение. Компьютерное доказательство опирается на три арифметических приложения и шесть препятствий. В Lean проверена часть доказательства. Препринт не проходил внешнего рецензирования.

[Сводная статья по-английски](konavle/konavle-exclusion.pdf) · [Краткий русский PDF](konavle/konavle-exclusion-ru.pdf) · [Редактируемый Word](konavle/konavle-exclusion-ru.docx?raw=1) · [Доказательства и данные](konavle/) · [Проверки](konavle/review.md)

Другой результат второй редакции касается четвёрок с равными крайними промежутками. В любом открытом интервале выше единицы есть бесконечно много отношений, исключающих такую четвёрку. См. теорему 3А и приложение Г.

[Доказательство для 4096](case4096/konavle-4096-ru.pdf) · [Word](case4096/konavle-4096-ru.docx?raw=1) · [Программы и данные](case4096/) · [Проверка в Lean](case4096/lean-audit.txt)

[Доказательство для 561](case561/konavle-561-ru.pdf) · [Word](case561/konavle-561-ru.docx?raw=1) · [Программы и данные](case561/) · [Проверка в Lean](case561/lean-audit.txt)

[Доказательство для 769](case769/konavle-769-ru.pdf) · [Word](case769/konavle-769-ru.docx?raw=1) · [Программы и данные](case769/) · [Проверка в Lean](case769/lean-audit.txt)

[Препринт в PDF](report/diophantine-septuple.pdf) · [Редактируемый Word](report/diophantine-septuple.docx?raw=1) · [Проверка кандидата](check.py) · [Доказательства в Lean](formal/) · [Границы независимой проверки](AUDIT.md) · [Рисунок к примеру Гиббса](report/gibbs-ru.svg)
