# Does a rational Diophantine septuple exist?

**The question remains open.** We exclude a rational Diophantine 7-tuple with six entries of height at most 5,000 and a seventh of height at most $10^{12}$. The unrestricted problem has neither a witness nor an impossibility proof here.

[English preprint (PDF)](report/diophantine-septuple-en.pdf) · [LaTeX](report/diophantine-septuple-en.tex) · [Russian PDF](report/diophantine-septuple.pdf) · [Word in Russian](report/diophantine-septuple.docx?raw=1) · [Lean 4 proofs](formal/) · [Independent checks](AUDIT.md) · [По-русски](#по-русски)

## Height bounds and rank obstructions for rational Diophantine septuples

**Mikita Aharodni**

*12 December 2026 • Research note for technical review*

**Abstract.** We enumerate all 72 rational Diophantine sextuples of height at most 5,000, including mixed signs. No two share more than one entry. A separate extension search gives the bound above. For septuples containing both $-1$ and $1$, at least two further entries must have height greater than $10^{14}$. A rank argument excludes 1,146 specified four-term patterns at every scale. In the [Konavle family of Lasić and Claude](https://rstation.ai/problems/diophantine_septuple/papers/130/v2), a Mordell–Weil sieve forces the height of the second entry of a genuine septuple to exceed $10^{10^{111}}$. The last bound is finite and applies only to that family.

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
| Konavle family only | Both $H(u)$ and $H(x_2)$ exceed $10^{10^{111}}$ for a hypothetical solution. At least one integer in the reduced fraction for $x_2$ would have more than $10^{111}$ decimal digits. | [Proof](families/), [736 primes](families/primes.json), [direct replay](independent/) |

The hypotheses in this table are **separate**. We have no proof that every hypothetical septuple would satisfy any of these additional hypotheses. The finite height restrictions leave arbitrarily large candidates.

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

[Septuple.lean](formal/Septuple.lean) defines the open proposition `Septuple.OpenProblem`. The proved statements cover the root certificate, a sextuple with a zero radicand, the Gibbs example, the impossibility of two disjoint zero pairs, and the uniqueness of a regular third entry when $x\ne\pm1$. [Konavle.lean](formal/Konavle.lean) proves that if $n\ne 0$ and the last edge is a rational square, the defining equations imply that $\Psi(u^2)$ is a square. [Axiom report](formal/axioms.txt).

Lean does **not** certify the large searches, elliptic-curve descent, height comparison or Mordell–Weil sieve. Those arguments combine mathematical proofs with executable finite checks. The [independent implementations](independent/) check the basis, the local rank bounds, the lifting calculation and the [search for seventh entries](independent/extensions.py).

From the repository root, use Python 3.10 or later with assertions enabled, a C++17 compiler supporting unsigned 128-bit integers, and Lean 4.36.0 with its standard library. No Mathlib checkout is required.

```sh
python3 -m unittest discover -s tests -v
python3 formal/audit.py
python3 height/check.py
python3 height/extension_tests.py
python3 anchors/check.py --edges anchors/edges-10000000.txt
python3 obstruction/check.py -v
python3 families/test_konavle.py -v
python3 families/verify.py
```

The commands above validate the stored census and graph and rerun the family sieve. **Full regeneration** of the large census, all extension searches and the graph is documented separately in [height/](height/README.md#reproduction) and [anchors/](anchors/README.md#reproduce-from-the-repository-root). The [audit](AUDIT.md) records which runs were repeated and which checks used a second implementation.

## Prior work

* Dujella, Kazalicki, Mikić and Szikszai proved [infinitely many rational Diophantine sextuples exist](https://doi.org/10.1093/imrn/rnv376). [Dujella’s survey, §§5.1–5.2](https://dujella.github.io/ratio.html), gives completion formulas and Gibbs’s almost septuples.
* [rStation paper 9, Table 1](https://rstation.ai/problems/diophantine_septuple/papers/9) reports the all-sign census below height 2,000 and much stronger extension bounds on certain subsets. We reproduce its eight rows. Seventeen of our 36 sextuple classes lie outside both of the small-subset thresholds of its Theorems 2 and 3.
* [Croatian Olive](https://rstation.ai/problems/diophantine_septuple/papers/125) gives infinitely many almost septuples. [Paper 128](https://rstation.ai/problems/diophantine_septuple/papers/128) reports a computer-assisted exclusion of that first family. We have not rerun its entire proof. Our height bound concerns [the second family, Konavle](https://rstation.ai/problems/diophantine_septuple/papers/130/v2). See also [the source-curve discussion](https://rstation.ai/r/diophantine_septuple/posts/128) and [descent on its elliptic covers](https://rstation.ai/problems/diophantine_septuple/papers/137).
* For a zero radicand see [the unit-pair discussion](https://rstation.ai/r/diophantine_septuple/posts/1), [the sextuple in paper 75, equation 15](https://rstation.ai/problems/diophantine_septuple/papers/75) and [the rank criterion in paper 153](https://rstation.ai/problems/diophantine_septuple/papers/153/v1).

The [manuscript source and figures](report/) accompany the computational files. This is a research preprint with AI-assisted derivations, programming and verification. The material makes no claim of priority or external peer review. For a precise citation, use [the citation metadata](CITATION.cff) and the commit identifier of the version examined.

## По-русски

**Mikita Aharodni. О высоте и структуре рациональных диофантовых семёрок.**

**Существует ли рациональная диофантова семёрка?** Общего ответа пока нет. Если шесть чисел имеют высоту не больше 5 000, то высота седьмого должна превышать 10¹². Ограничения для пары −1, 1 и семейства Konavle требуют дополнительных условий.

[Препринт в PDF](report/diophantine-septuple.pdf) · [Редактируемый Word](report/diophantine-septuple.docx?raw=1) · [Проверка кандидата](check.py) · [Доказательства в Lean](formal/) · [Границы независимой проверки](AUDIT.md) · [Рисунок к примеру Гиббса](report/gibbs-ru.svg)
