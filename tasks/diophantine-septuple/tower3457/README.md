# Norm lifts and local Cassels–Tate products for the rational Diophantine sextuple S3457

**Mikita Aharodni**

16 December 2026 · Research note for technical review

Can the six rational numbers in [S3457](../unbounded/S3457.csv) be extended to a rational Diophantine septuple? **The extension problem is still open.** All 28 prescribed square classes have now been lifted to the seven marked fields of degree 32. The local calculation gives a product of −1 on a specified set of 44 primes. The [companion paper](../global3457/) computes the global pairing. The rank bounds for the genus-two Jacobian remain 1 through 3.

[Research note, PDF](norms.pdf) · [LaTeX source](norms.tex) · [44-prime table](data/local-products.csv) · [Arithmetic verifier](verify.py) · [Lean identities](Norms.lean) · [По-русски](#по-русски)

## 1. The norm calculation

The original question asks for seven distinct nonzero rationals such that adding one to any of the 21 pairwise products gives a rational square. Signs are unrestricted and zero is allowed as a square. See the [FrontierMath problem](https://epoch.ai/frontiermath/open-problems/diophantine-septuple). This calculation concerns one fixed sextuple. It asks for a seventh entry distinct from the six given ones, without imposing a height bound.

For each of the seven marked models, let $K$ be the quadratic base, $F=K(\sqrt a)$ and $E=K(\sqrt a,\sqrt b,\sqrt c,\sqrt d)$. For the four fixed quartic inputs $u_{mj}$ we give elements $H_{mj}$ in $E$ and nonzero factors $s_{mj}$ in $F$ with

$$
 N_{E/F}(H_{mj})=u_{mj}s_{mj}^2.
$$

This is equality of the prescribed norm classes modulo squares. The key construction is to obtain two degree-16 elements with the same relative norm and add them. Theorem 1 gives the identity, and Lemma 2 gives a local criterion. The retained equations have 1,344 obstructed three-coordinate sections when all three choices of pivot are included. Their solutions use all four coordinates.

| Data | Interpretation |
|---|---|
| [Octic witnesses](data/octic.json) | 84 rows with four coefficients in the quadratic field |
| [Multipliers](data/multipliers.json) | 84 rows for three choices of pivot. The final lifts use the 28 keys ending in `-1` |
| [Degree-16 witnesses](data/sixteen.json) | 56 pairs of binary norm solutions over the quartic field |
| [Expansions](data/expanded.zip) and [digests](data/expanded-sha256.json) | 28 elements, their signs and the factors $s_{mj}$ |
| [Projector index](data/projectors.json) | 28 archives with counts and SHA-256 digests of the coefficients and scale corrections |

The model masks are 47, 50, 38, 34, 37, 43 and 42. Targets and radicals are numbered from zero. The first three masks use the first quadratic base. A pair of rational strings represents the coefficients of $1,\sqrt k$. Within an expansion, bits 0 through 3 of a monomial index select the square roots of $a,b,c,d$, respectively. The JSON key `square` stores $s_{mj}$ itself. Each `lift` has 16 coefficients over $K$, of which the last four vanish.

## 2. What the local computation establishes

The target is the pairing of a half of the shifted torsor with the sum of the two residual classes, as in equation (8). Each weight in the torsion basis is the product of the other three lifts at its mask. We verified 3,969 nonzero norm factors, 112 scale identities and corrections making the first arguments have even valuations away from a fixed set of 180 primes.

Two lists of places play different roles.

* At the real place and the preceding 76 finite primes, 7,828 of 26,520 weights are local squares. These entries give trivial symbols regardless of the first argument. The [transition calculation](transport/README.md) also checks 32 constants, 8,192 finite-field sign identities and 1,084 local square conditions on the shifted lift.
* Among 121 further good primes below 3,600 where both bases split, 44 allow all terms to be evaluated using valuation parity. The other 77 have at least one odd weight valuation. The 44 primes account for 20,704 symbols. In the initial normalization 23 rational-place products are negative. After the same global change of scale at every place only 1097, 2083 and 3083 give negative products on this list. The [table](data/local-products.csv) distinguishes both choices.

The common partial product −1 does not decide the global sign. A scale change can alter individual local products. For example, the product at 1097 changes sign. The [detailed data](data/local-products.json) include one witness to an odd lift valuation at each of the other 77 primes. Its coordinates are mask, residue of the base root, sign mask, target index and valuation. The off-diagonal change of basis is invertible modulo two.

## 3. Restrictions on further descent

[Theorem 7](norms.pdf#page=9) gives an obstruction at 223, 409 and 487. In the field of mask 38, products of the specified conjugates, squares and factors fixed by a nonidentity element of the indicated four-element group cannot supply the needed norm classes with even valuations at every place outside the 180 primes. The three intermediate fields allowed in this statement matter. Other norm representatives remain possible.

Proposition 8 reduces the omitted product to a comparison of the normalized functions with functions over the rationals. A [finite detection theorem](detection/README.md) shows that the characters at 35,744 specified places distinguish square classes with even valuations outside those 180 primes. The character values of the required comparison constants remain to be computed. The other remaining task is evaluation at compatible local points on the support. A nontrivial global sign would force rank one by the preceding descent.

Further details are in the [projector construction](projectors/NOTES.md), [vertical corrections](projectors/CORRECTIONS.md) and a separate [obstruction to using cyclic subgroups of the four-torsion](CYCLIC.md).

## 4. Reproduction

Run these commands from `tower3457` with assertions enabled. Keep the sibling input directories together. The standard-library checks were tested in Python 3.14.2. They verify the sextuple, field degrees, conics, norm identities, all expanded coefficients, section obstructions, the three-prime relation and the finite ranks used in the detection theorem.

~~~sh
python3 -B verify.py
python3 -B reject_norms.py
python3 -B detection/check.py ..
~~~

The following commands require Python with gmpy2, tested with 2.3.2. The first checks all projectors, ideal corrections and both local products, including a repeat at a second precision. The second runs two deliberate corruption tests.

~~~sh
python3 -B projectors/run.py
python3 -B projectors/reject.py
~~~

For an independent calculation use the Python interpreter distributed with SageMath 10.10. A Sage shell with its Python first on PATH suffices.

~~~sh
python3 -B weights.py
python3 -B ramified.py
python3 -B transport/run.py
python3 -B projectors/sage_three.py
python3 -B projectors/recurrence.py
python3 -B projectors/sage_vertical.py
python3 -B detection/sage_audit.py
python3 -B search/run.py 47-0-2
~~~

The last command reconstructs the two targets of one retained split and solves both quadratic norm equations anew. The option `all` in place of the key selects all 56 splits. Discovery of a useful split and verification of its solution are separate operations. The exact verifiers use the supplied witnesses directly. The [logs](logs/) record the runs and test boundaries.

Lean 4.36.0 needs only its standard library. The files verify five ring identities and six results on integer parity and closure under products and inverses. The valuation data, number fields, geometric arguments and Cassels–Tate pairing are outside the formalization. Each file prints its axiom dependencies.

~~~sh
lean Norms.lean
lean Parity.lean
lean ThreePrimes.lean
tectonic norms.tex
~~~

See the [ramified-place check](ramified.py) and [correction record](../global3457/CORRECTION.md) for the residue-degree-one calculation.

## 5. Sources and status

The earlier [four-descent](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/rank3457/descent.pdf), [eight-descent](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/mixed3457/mixed.pdf) and [shifted eight-cover](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/sixteen3457/NOTES.md) fix the model and the inputs. The present note supersedes the earlier open step concerning explicit preimages in degree 32. The descent interpretation uses those earlier arguments. AI tools assisted with mathematical analysis, implementation, independent arithmetic checks and exposition. The note has not been externally peer reviewed.

## По-русски

Для одной фиксированной диофантовой шестёрки S3457 построены все 28 подъёмов в семь полей степени 32. [На странице 8](norms.pdf#page=8) приведён расчёт для 44 простых. [На странице 9](norms.pdf#page=9) доказано ограничение на замену найденных элементов. [Страница 10](norms.pdf#page=10) описывает, как свести недостающий вклад к сравнению функций. [Глобальный расчёт](../global3457/#по-русски) даёт знак +1. Возможность добавить седьмое число остаётся открытой.
