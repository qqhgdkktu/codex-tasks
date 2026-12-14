# Verification of the mixed pairing for S3457

Mikita Aharodni, 14 December 2026. This record accompanies [the working paper](mixed.pdf). It describes a computer-assisted argument and the limits of the checks.

## Input and claim

The [earlier descent](../rank3457/descent.pdf) supplies a seven-dimensional two-Selmer group, rational torsion of order 16 and surjectivity from level four to level two. Its [driver](../rank3457/verify.sh) was rerun separately. The [record](logs/previous.txt) includes the rank calculations over the 26 quadratic fields and the previous Lean checks. The present driver rechecks the input identities it uses. It does not reconstruct the full two-descent.

The new calculation gives a global sign of +1 in (15). The geometric interpretation uses [Creutz and Viray, Theorem 6.1](https://www.math.canterbury.ac.nz/~b.creutz/Papers/CreutzViray_Curves.pdf#page=20). The passage to level eight uses the Kummer sequences and [Cassels–Tate duality](https://arxiv.org/abs/math/9911267). The proof of (16) and the elementary divisors are in Section 9.

## Driver and evidence

Run [verify.sh](verify.sh) as described in the [readme](README.md). The reference run used Python 3.13.18 with SageMath 10.10, PARI 2.17.4 and Lean 4.36.0, with assertions enabled. [Full standard output](logs/full.txt) records each real or exceptional local product. Place 0 denotes infinity. Field labels 0 and 1 mean $K_A$ and $K_B$. File indices 0 to 3 mean the four paper indices 1 to 4.

| Check | What would cause failure |
|---|---|
| [Compact test](../rank3457/compact.py) and [norm input](../rank3457/quadratic/checkaligned.py) | A dependent Kummer coordinate combination, a missing quadratic lift or an incorrect norm class. Only the four character rows enter (12). |
| [Certificates](certificates.py) | A wrong quintic model, twist value, norm decomposition, sign, transition or descent datum. All 193 factors and both field embeddings are checked by exact arithmetic. |
| [Matrix specialization](split.py) | Failure of an adjoint, cocycle, projection or invariance identity on the 16 sign patterns at a split prime. This is a finite check of the formulas. |
| [Local lifts](localpoints.py) and [special places](special.py) | Failure to solve the local square conditions or to transport the chosen point. The dyadic sign test explicitly excludes opposite roots after equality of squares has been proved. |
| [Twisted trace](functions.py) and [projection](direct.py) | Different square classes, insufficient precision, or disagreement of the symbols. The two computations share the point construction and basic radical arithmetic. |
| [Vertical valuations](outside.py) and [integer calculation](outside_integer.py) | Missing support, a composite factor, or disagreement of the two lists of valuation parities and unit characters, up to the order of the split places. |
| [Global calculation](pairing.py) | A different product for the second auxiliary choice, failure to reconstruct a norm square class, or different sign counts. |

Negating two root multipliers in the descent datum preserves all five squares and their signed product. The negative control in `certificates.py` verifies that this alteration fails the comparison with the conjugate transition at a regular fiber. The transitions themselves are justified by the constant deck transformation argument of Section 4.

## Numerical checks

There are 76 finite primes in the exceptional set. Among its 75 odd primes the total product is negative at 32. The dyadic product is negative, and the real product is positive. For the other places the negative counts, grouped first over each rational prime for each function, are 30, 36, 44, 44 and 39, 38, 33, 35. The union of the support lists contains 731 proved primes, including the 76 exceptional primes. Outside the lists the parity argument uses the actual prime divisors of the integers in (5), even when their square classes alone would give less information.

The eight rational norm square classes have representative lengths 3269, 2481, 2655, 2843, 5001, 3799, 2405 and 3693 bits. Each reproduces the local unit tests. To retain all the parity data, run these commands once in this folder with a Sage-enabled Python and a fresh output name.

~~~sh
python3 -B pairing.py result.json
python3 -B outside_integer.py result.json
~~~

## Formal scope and review

[Mixed.lean](Mixed.lean) uses Std only. Three identities over the rationals check the discriminant and two products from Lemma 2. The parity theorem checks the supplied counts, and the exponent theorem deduces three factors of order eight, none of order four and four of order two from the three stated orders. The last theorem checks the numerical cutoff for the [separate bound](FORCING.md). The parity theorem is axiom-free. The five others list only `propext`, `Classical.choice` and `Quot.sound`. These checks do not establish the identities over the function field, the Selmer orders or the local signs.

A separate AI-assisted audit reconstructed the projection and vertical calculations, checked the dyadic Hilbert symbols in PARI and reviewed the geometric argument. It reused the local point routines and basic radical arithmetic, and accepted the previous Selmer calculation as input. The written proof was clarified to state the full support test for each integer in (5). The original forcing-prime lemma and table received a [separate check by Cinna Davis](https://github.com/1337isnot1337/solved-conjectures/pull/1303#issuecomment-7707160375). Her check did not cover this descent. No external peer review of the paper is claimed.
