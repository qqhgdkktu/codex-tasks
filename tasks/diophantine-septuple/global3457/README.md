# A global Cassels–Tate pairing and the 16-Selmer group of the Jacobian attached to S3457

**Mikita Aharodni**

16 December 2026 · Research note for technical review

Can the rational Diophantine sextuple [S3457](../unbounded/S3457.csv) be extended to a rational Diophantine septuple? **This remains open.** The global Cassels–Tate pairing at this step vanishes. Together with the preceding descents the computation gives a 16-Selmer group of order 65,536. The rational rank remains between one and three.

[Preprint, nine pages](pairing.pdf) · [LaTeX](pairing.tex) · [Local products](data/places.csv) · [Short audit](logs/audit.txt) · [Lean](Descent.lean) · [По-русски](#по-русски)

## Statement

Let $T$ be the six entries of S3457. An extension would be a rational number $x$ outside $T$ and different from zero such that all six numbers $1+ax$ for $a\in T$ are rational squares. Signs are unrestricted and zero is allowed as a square. Let $J$ be the Jacobian of the smooth completion of $y^2=\prod_{a\in T}(1+ax)$. A seventh entry would give at least two independent 83-adic logarithms on $J$ by the [orbit calculation, Section 10](../torsion3457/orbits.pdf).

Let $A$ denote the 2-primary part of the Tate–Shafarevich group. Use $e_1,e_2$ for the images of the final two basis vectors of the [two-descent](../rank3457/descent.pdf). With the [eight-descent](../mixed3457/mixed.pdf) and the [shifted cover](../sixteen3457/NOTES.md) as inputs, for any $b\in A[8]$ with $4b=e_2$ the calculation gives

$$
\langle b,e_1\rangle_{\rm CT}=0,
\qquad A[8]=2A[16],
\qquad \operatorname{Sel}_{16}(J)\simeq(\mathbb Z/16)^3\oplus(\mathbb Z/2)^4.
$$

No assumption of finiteness of the full Tate–Shafarevich group enters the argument. A vanishing value allows another lift. It does not produce a new rational divisor. The next test on this route would take $c\in A[16]$ with $8c=e_2$ and evaluate $\langle c,e_1\rangle_{\rm CT}$. That value is unknown.

## Calculation

The [earlier degree-32 note](../tower3457/norms.pdf) gives a negative product over a set of 44 primes. A global change of scalar can change a partial product. This calculation recovers 28 comparison classes up to quadratic-field factors and removes these factors by Hilbert reciprocity. It uses one completion over each relevant place of a quadratic base. See [the split-character argument](SIGN-AUDIT.md), [the local-point construction](local/README.md) and Sections 2–7 of the preprint.

| Check | Result |
| --- | ---: |
| Split samples over seven marked models | 2,234 |
| Conjugate embeddings counted with marks | 35,744 |
| Individual signs compared with direct finite-field projectors | 142,976 |
| Comparisons after eliminating one common sign per block | 134,040 |
| Certified factors of the 28 representatives | 893 |
| Quadratic-base rows with four symbols each | 2,258 |
| Negative symbols in 9,032 entries | 2,346 |
| Negative rational-place products in 437 retained places | 222 |
| Global multiplicative sign | +1 |

The support check includes 58 additional primes dividing the content of intermediate norm terms. Their 110 rows have odd total parity. The [integer check](support.py) rebuilds the intermediate square classes and the weight rows at all real and odd places. The [second summation](linear.py) uses 2,906 restriction equations of rank 2,360. It detects the four target functionals for mask 112 and gives diagonal bits 1, 0, 0, 1. This is a separate aggregation of the same local classes. The [reciprocity check](diagnosis.py) verifies the two cancellations against generators.

### Ramified places

At a ramified quadratic place the residue field is unchanged. For example, in $\mathbb Q_5(\sqrt{10})$ the element $5$ becomes a unit times the square of a uniformizer. That unit is $1/2$, a nonsquare modulo 5. Taking the residue character of the norm would incorrectly discard this bit. The [ramified check](../tower3457/ramified.py) tests the classifier in explicit fields and computes the affected weights by a second method. The [correction record](CORRECTION.md) gives the scope of the recalculation.

## Reproduction

Use the complete directory tree. Run these commands from this directory. The reduced table takes only standard Python 3.10 or later. The integer check also needs the neighbouring input directories. Both finish without SageMath.

~~~sh
python3 -B table.py
python3 -B support.py
~~~

The first command verifies the Hilbert-symbol rules using the retained local classes, the four negative counts 615, 564, 592 and 575, and the 437 place signs. It also checks the Lean input list against the CSV and rejects five modified rows. This step takes the local evaluations as data.

For the next commands use the Python interpreter distributed with SageMath on PATH. The tested versions were Python 3.13.18, SageMath 10.10, PARI 2.17.4 and gmpy2 2.3.2. Run with assertions enabled.

~~~sh
python3 -B replay.py audit
python3 -B replay.py characters
python3 -B replay.py direct
python3 -B replay.py local
python3 -B replay.py second
~~~

* **audit** checks the bridge, dyadic translations, reduced table, row space and reciprocity identities.
* **characters** computes the split characters, proves the support of the factors and checks the relative signs at the actual sample primes.
* **direct** recomputes the split characters with explicit matrix projectors over finite fields. It uses the same recorded coefficients and sample points. The all-place check can be divided into two processes using the commands below.
* **local** reconstructs the local points, second projectors, vertical valuations and scalar corrections, then recomputes the full sum. **second** changes precision and uses a direct projector on the point evaluations. The command with argument **all** runs these stages sequentially and also compares the two sets of dyadic elements modulo squares. These stages are substantially slower than the reduced audit.

~~~sh
python3 -B audit_full.py .. data 0 2
python3 -B audit_full.py .. data 1 2
~~~

For the preceding input checks use the same interpreter and Lean 4.36.0 on PATH.

~~~sh
python3 -B ../tower3457/projectors/run.py
python3 -B ../sixteen3457/run.py
SAGE_PYTHON="$(command -v python3)" sh ../mixed3457/verify.sh
SAGE_PYTHON="$(command -v python3)" sh ../rank3457/verify.sh
SAGE_PYTHON="$(command -v python3)" sh ../torsion3457/verify.sh
lean Ledger.lean
lean Descent.lean
tectonic pairing.tex
~~~

## Evidence and limits

The [audit log](logs/audit.txt), [character check](logs/characters.txt), [direct comparison](logs/audit-summary.log), [primary point reconstruction](logs/clean-run.log), [comparison of local classes](logs/compare-final.log), [primary sum](logs/combined-final.log) and [second sum](logs/combined-high.log) record the completed checks. The corrected [primary run](logs/full-local.log) and [second run](logs/full-second.log) each reconstruct the odd and real data and repeat the two aggregations. The 955 main rows, 59 further split-chart rows and 51 doubly inert rows agree. The 28 dyadic products passed explicit square tests. The combined **all** command is supplied for convenience. The recorded runs used the component checks. No serialized local Sage objects are distributed.

The [Lean ledger](Ledger.lean) proves the sum of the 437 supplied bits by kernel reduction. The [abstract proof](Descent.lean) derives vanishing on the required subgroup from the one measured value, bilinearity, alternation and the stated earlier descent hypotheses. It makes the annihilator theorem explicit in the lifting step. It also checks the elementary-divisor arithmetic. The [axiom report](logs/lean.txt) records only standard Lean axioms. The number fields, cohomological interpretation, local evaluations and identification of the stored data are outside the formalization.

The mathematical setting is described by [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9), [Creutz and Viray, Theorem 6.1](https://arxiv.org/abs/1403.2924) and [Poonen and Stoll](https://arxiv.org/abs/math/9911267). The [general rational Diophantine 7-tuple problem](https://epoch.ai/frontiermath/open-problems/diophantine-septuple) requires all 21 pairwise conditions. This note treats one fixed sextuple. AI tools assisted with analysis, implementation, separate computational checks and exposition. There has been no external peer review.

## По-русски

Глобальное спаривание Касселса — Тейта на этом шаге равно нулю. Из 437 мест в пересчитанной формуле 222 дают отрицательный знак. Результат позволяет поднять классы с уровня 8 на уровень 16. С учётом предыдущих спусков группа Сельмера уровня 16 имеет 65 536 элементов.

Ранг якобиана остаётся в пределах от 1 до 3. При ранге 1 шестёрка S3457 не продолжалась бы до семёрки. Вопрос о ранге и общая задача о рациональной диофантовой семёрке остаются открытыми. Сводные числа приведены на странице 7, следствие для группы Сельмера и следующий тест на странице 8.
