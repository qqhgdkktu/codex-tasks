# Relative covers and a norm obstruction for the next descent on S3457

**Mikita Aharodni**

16 December 2026 · Research note for technical review

**Can one determine the 32-Selmer group of the Jacobian attached to S3457?** The next pairing is still unknown. The restriction equations leave **256 orbits of covers** modulo two-Selmer twists. Eight binary tests on a rational descent of one reference orbit would select the everywhere locally soluble orbit. Direct products of norms from the seven next marked fields cannot supply a nonzero target.

[Preprint](lift.pdf) · [LaTeX](lift.tex) · [Reference orbit and eight twists](data/candidates.json) · [Elimination](logs/recover.txt) · [Lean 4](Tests.lean) · [По-русски](#по-русски)

## 1. The question and the reduction

Let $T$ be the six entries of [S3457](../unbounded/S3457.csv) and let $J$ be the Jacobian of $y^2=\prod_{a\in T}(1+ax)$. A seventh entry would be a rational $x\notin T$ with $x\ne0$ such that every $1+ax$ is a square in $\mathbb Q$, allowing zero. The [orbit calculation, Section 10](../torsion3457/orbits.pdf) would then force rank at least two.

The [previous pairing](../global3457/pairing.pdf) gives a locally soluble relative cover of the [shifted eight-cover](../sixteen3457/NOTES.md) inducing multiplication by two over an algebraic closure. Write $c$ for its class, so $8c=e_2$ in the Tate–Shafarevich group. A nonzero value of $\langle c,e_1\rangle$ would force rank one. We have neither evaluated this value nor constructed the full rational equations of the sixteen-cover.

A local square class over a marked field may lose a bit visible over the rationals. We first determine which global twists can survive that loss of information. We then identify the rational evaluations that distinguish the survivors. The 256 intermediate orbits do not count rational divisors or elements of the 32-Selmer group.

## 2. Data and checks

Use the Python interpreter distributed with SageMath 10.10, with gmpy2, and Lean 4.36.0. Keep the sibling directories and run these commands from this directory. Assertions are required.

~~~sh
python3 -B recover.py
python3 -B simultaneous.py
python3 -B degree.py
python3 -B replay.py local
python3 -B direct47.py
lean -j1 Tests.lean
~~~

| Check | Input and expected result |
|---|---|
| [Elimination](recover.py) | The [2,258 preceding rows](../global3457/data/contributions.json) and [1,531 additional rows](data/extra.json) give an affine projection of dimension 155. A second elimination using only the first 191 additional rows gives the same projection. Losing the ramified unit bits generates a contradiction. |
| [Simultaneous calculation](simultaneous.py) | The [original local witnesses](../unbounded/genus2/certificates/fast_cert.json) and the good-prime unramified images give 23,288 scalar equations with 1,386 local pivots. There are 8,921 independent conditions on 9,076 coefficients. The reference point and all eight differences pass. [Log](logs/simultaneous.txt) |
| [Degrees](degree.py) | At pairs of places above the same base place, differences of residue characters have rank four for each model, even after scalar twists. See the [witnesses](logs/degree.txt). |
| [Local norm obstruction](local47.py) | At six primes the common kernel of the valuation rows is $\{0,112\}$. The prime 47 leaves only zero. The [local computation](logs/47.txt) tests both bases, 32 first-stage masks per base and all 128 further shifts in each exceptional case. |
| [Direct computation at 47](direct47.py) | A [separate evaluation](logs/direct47.txt) of mark 42 uses the actual archived polynomials in all 16 embeddings. At precisions 80 and 240 every one of the 2,048 shifted spans contains the nonsquare unit. |
| [Lean](Tests.lean) | Three kernel identities for the supplied bit rows, by reduction with the Lean kernel. The [axiom audit](logs/lean.txt) reports only propositional extensionality. |

[The reference data](data/candidates.json) specify four lists of zero-based generator indices per mark in the [two quadratic bases](../tower3457/detection/). Each twist is a tuple of four signed rational integer representatives. The eight triples record the rational place, local test mask and response to the eight twists. The response matrix has rank eight. In the quotient by the local Kummer image the eight differences have rank two at 2, rank one at eleven other places and zero elsewhere. Exactly 96 subsets of seven places have full rank. One choice is $2,13,23,113,283,383,1777$.

The two eliminations share the observation forms. They use different elimination orders and different constructions of the local images. For the input geometry see [the projector construction](../tower3457/projectors/NOTES.md), [the character test](../tower3457/detection/) and [the correction for ramified quadratic places](../global3457/CORRECTION.md).

## 3. Reconstructing the additional observations

~~~sh
python3 -B replay.py points
python3 -B replay.py second
tectonic lift.tex
~~~

Both stages run in temporary directories. The option `--coefficients DIR` reuses previously reconstructed `rho.json` and `rho-base.json` after checking their SHA-256 digests. The recorded [first](logs/points.txt) and [second](logs/second.txt) runs used this option. Without it, [the driver](replay.py) invokes the transition scripts first. Both runs compare the 97 vertical and 1,434 point observations to the stored values for the [specified branches](data/branches.json). The point stages use different precisions and projector evaluations, with common geometrical inputs.

The obstruction to a product of norms is confined to the indicated fields, their finite extensions and the stated twists. Other representations of a Brauer class remain possible. Neither the general [rational Diophantine septuple problem](https://epoch.ai/frontiermath/open-problems/diophantine-septuple) nor the extension of S3457 is decided here. AI tools assisted with analysis, implementation, separate computational checks and exposition. The geometry and larger computations are outside the Lean formalization. This work has not undergone external peer review.

## По-русски

Осталось 256 вариантов накрытия с точностью до скручивания классами группы Сельмера уровня 2. Ровно один вариант имеет локальные точки везде. Чтобы его выделить, достаточно вычислить восемь значений над рациональными локальными полями. Известно, как они меняются при смене варианта. Их значения для исходного варианта неизвестны.

Для семи построенных башен полей следующий уровень даёт степень 512. В этих полях препятствие при семи простых исключает прямое повторение прежнего метода через произведения норм. Спаривание для перехода к уровню 32, точный ранг и возможность продолжения S3457 пока не установлены.
