# Local signs and quadratic divisors for the Diophantine sextuple S3457

**Mikita Aharodni**

16 December 2026 · Research note for technical review

**Which of the 256 possible relative sixteen-cover orbits is everywhere locally soluble?** In the [reference basis](../lift3457/data/candidates.json) the answer is the twist with mask **87**. The requested eight test values, in the order of the [earlier reduction](../lift3457/lift.pdf), are **0, 1, 0, 0, 0, 1, 0, 0**. This calculation uses the previous geometric and descent results. The value of the next Cassels–Tate pairing and the existence of a seventh entry are still unknown.

[Preprint](signals.pdf) · [LaTeX source](signals.tex) · [Calculations](replay.log) · [Lean 4](Orbit.lean) · [Quadratic divisors](../point3457/) · [Norm factors](../fibres3457/) · [По-русски](#по-русски)

## The question

For each of the six entries $a$ of [S3457](../unbounded/S3457.csv), require $1+ax$ to be a rational square for the same nonzero rational $x$ outside the sextuple. The general [rational Diophantine septuple problem](https://dujella.github.io/pdf/open2.pdf#page=9) allows both signs and zero squares. The present argument treats the Jacobian $J$ of $y^2=\prod_a(1+ax)$ for this fixed sextuple. A seventh entry would force at least two independent directions by the [orbit calculation, Section 10](../torsion3457/orbits.pdf). The rank bounds are still 1 and 3.

The [previous global pairing](../global3457/pairing.pdf) gives a locally soluble relative cover $Y\to X$ above the shifted eight-cover, with $8[Y]=e_2$. The new tests identify its orbit up to two-Selmer twists. A point of $X$ over a completion gives four classes modulo the local Kummer image. An annihilating functional gives the same bit at every such point. For a test with response $u$, the bit of the reference descent must equal $u\cdot z$ if the twist $z$ is locally soluble. All masks below start with the least significant bit.

| Prime | Original functional | Response | Bit | Method |
| ---: | ---: | ---: | ---: | --- |
| 2 | 1028 | 246 | 0 | Mask 1029 with the same response |
| 2 | 864 | 16 | 1 | Mask 1400 with the same response |
| 13 | 65 | 245 | 0 | Mark 37 |
| 23 | 144 | 76 | 0 | Mark 43 |
| 113 | 193 | 85 | 0 | Mark 43 |
| 283 | 193 | 124 | 1 | Mark 34 |
| 383 | 132 | 177 | 0 | Mark 38 |
| 1777 | 16 | 20 | 0 | Mark 38 |

The dyadic equalities use the existence of a soluble orbit and the agreement of the two response rows. The two original dyadic expressions were not evaluated directly. A second full-rank system replaces the rows at 23 and 283 with $(106207,19,72,1)$ and $(26339,67,220,1)$. The systems share six rows. Mask 87 means the product of the rational twists at indices 0, 1, 2, 4 and 6, after quotienting by the two-Selmer group. The index depends on the basis.

## First projector coefficient

This supplies the notation for equation (5) of the preprint. Use the first projector from [signed transitions](../tower3457/transport/README.md) with $e_j^2=a_j$ and $e_4=\prod_{j<4}e_j$. For $j\ne i$ let $\mu'_j=e_i e_j$ and let $s'_j$ multiply the positive factors in the four operators of this projector. Here $L_f$ and $\lambda_f$ refer to the first projector, and $h_f$ is the size of its difference mask. Write $d_*/\lambda_*$ for its normalization, $S_1$ for the sum on the input one and $r_{0i}$ for the fixed tangent scale. The choices in [normal.py](normal.py) and [value.py](value.py) are

$$
 P=\frac{d_*}{\lambda_*}\frac{a_i e_i a_4}{\prod_{j\ne i}s'_j}
       \prod_f\bar L_f\lambda_f^{[h_f\ge3]},
 \qquad
 H_1=\frac{r_{0i}S_1}{4}\frac{\prod_{j\ne i}s'_j}{\prod_{j\ne i}\mu'_j}.
$$

Indeed $\prod\mu'_j=a_i e_i a_4$ and $(\mu'_j/s'_j)^2=\prod_{f:j\in N_f}\lambda_f$. Group the conjugate pairs in the all-negative eigenvector entry and apply the even-mask correction. A factor of size $h$ contributes $\bar L/\lambda^{1+\lfloor h/2\rfloor}$ before the scale adjustment. Since $h-1-\lfloor h/2\rfloor=[h\ge3]$ for $1\le h\le4$, the normalized formula for $\gamma_i$ becomes $P H_1^2$.

## Checking the calculation

Use the task directory from [revision 4bf74bc](https://github.com/qqhgdkktu/mathematical-proofs/tree/4bf74bc4a2603f07eee9ee0adadc6a41f147266f/tasks/diophantine-septuple) together with these three new directories. The scripts use Python 3.13 with SageMath 10.10, gmpy2, and Lean 4.36.0. Run with assertions enabled in this directory.

~~~sh
python3 -B independence.py
python3 -B ../lift3457/degree.py
python3 -B verify_rows.py
lean -j1 Orbit.lean
python3 -Bu replay.py --workers 3 > /tmp/s3457-ordinary.log
python3 -Bu replay.py --workers 3 --extra 57 > /tmp/s3457-higher.log
cmp /tmp/s3457-ordinary.log replay.log
cmp /tmp/s3457-higher.log replay.log
shasum -a 256 -c SHA256SUMS
~~~

The [driver](replay.py) works in a temporary directory. It reconstructs the two transition files and checks their SHA-256 digests. The first recorded run used the optional `--coefficients DIR` to reuse these two files after the same checks. The higher-precision run rebuilt both. The calculations cover 23 distinct rational primes. [cases.py](cases.py) records the conjugations, comparison branches and root orientations. [traceform.py](traceform.py) constructs exact trace coefficients. [pick.py](pick.py) checks the selected quadratic-field square after a modular filter. [evaluate.py](evaluate.py) uses three split comparison places for each of the ten signs. [check.py](check.py) recomputes the Kummer conditions, both linear systems and the original responses.

The two runs agree byte for byte. They share the algebraic formulas, inputs and SageMath implementation. [verify_rows.py](verify_rows.py) checks the retained finite data against the Lean inputs with standard Python. The three orbit theorems use only `propext`. The count of admissible masks also uses `Classical.choice` and `Quot.sound`. See the [axiom audit](lean.log). The geometry, comparison hypotheses and local calculations are outside Lean. An independent AI-assisted check examined the sign transport and the norm arguments. AI tools assisted with analysis, implementation and exposition. There has been no external peer review.

## По-русски

Две системы локальных условий выбирают маску 87 из 256 возможных орбит накрытий. Шесть нечётных тестов вычислены напрямую. Для двух тестов при 2 использованы другие линейные формы с теми же откликами на скручивания, а затем существование всюду локально разрешимой орбиты.

[Спуск по точкам](../point3457/#по-русски) даёт границу $|d|>10^{10}$ для поля сопряжённой пары, если её класс по модулю 2 лежит вне известного подпространства. [Норменные уравнения](../fibres3457/) дают явные множители в пяти квадратичных полях. Для следующего спаривания нужны представители выше по башне полей и полная сумма локальных вкладов. Продолжение S3457 и общая задача о рациональной диофантовой семёрке остаются открытыми.
