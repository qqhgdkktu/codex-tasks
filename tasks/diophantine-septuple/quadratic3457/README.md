# Can S3457 be extended to a rational Diophantine septuple?

**The only common solution for S3457 is zero.** We give a computer-assisted proof of the same result for four more fixed sextuples. There is no height restriction. The general existence question for rational Diophantine 7-tuples remains open.

**Mikita Aharodni** · 16 December 2026 · Research preprint for technical review

[Paper, 15 pages](quadratic.pdf) · [LaTeX](quadratic.tex) · [Результат по-русски](RESULT-RU.md) · [Audit and limitations](AUDIT.md) · [Reproduction script](verify.sh) · [Lean for S3457](Slope.lean) · [Four further cases](OrbitSlope.lean)

## Statement

Let $E$ be the elliptic curve $Y^2=(X+2673)(X-972)(X-1100)$, with $P=(0,53460)$ and $S=(1296,15876)$. Write

$$
V_h=\{-55/36,-27/20,5/9\}\cup\{X(hP+jS)/1485:j=0,1,2\}.
$$

For each of the five indices below the six entries are distinct, nonzero and satisfy $1+tu\in\mathbb Q^2$ for all different $t,u\in V_h$. Theorems 1 and 2 give

$$
\{x\in\mathbb Q:1+tx\in\mathbb Q^2\text{ for every }t\in V_h\}=\{0\}.
$$

Here $\mathbb Q^2$ denotes squares, including zero. Since $S$ has order three, $V_{-h}=V_h$. The statement makes no assertion for a general index $h$ or for a different starting triple. See [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9) and the [FrontierMath question](https://epoch.ai/frontiermath/open-problems/diophantine-septuple).

| Fractions | Working prime | Lower bound on the valuation of a nonzero candidate | Global coefficients | Local coefficients | Difference modulo the prime | Arithmetic |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| [V₃, S3597](v3/V3.csv) | 83 | 3 | 43, 59 | 74, 27 | 71 | [Run](v3/check.log) |
| [V₅, S3457](S3457.csv) | 83 | 3 | 57, 59 | 27, 27 | 49 | [Run](verification.log) |
| [V₇](v7/V7.csv) | 101 | 3 | 18, 79 | 45, 90 | 96 | [Run](v7/check.log) |
| [V₉](v9/V9.csv) | 83 | 2 | 9, 59 | 76, 27 | 35 | [Run](v9/check.log) |
| [V₁₁](v11/V11.csv) | 83 | 2 | 48, 59 | 37, 27 | 30 | [Run](v11/check.log) |

## Where the obstruction comes from

A proposed extension supplies two rational points with the same parameter $x$. Three square conditions give an elliptic curve of rank one. Five give a genus-two curve whose Jacobian has rank two. The sixth condition restricts the possible residues of $x$ through the elliptic sieve. The rank calculation for this five-factor model is independent of the unresolved rank of the earlier six-factor Jacobian.

On the common line the two homogeneous lifts have degrees two and one. Consequently their finite contributions away from the working prime cancel with weights $1,-2$ after subtraction at zero. At bad primes this requires the residue restrictions in §§3, 5 and 8. In particular a blanket assertion for all points of the five-factor curve would fail. At 5 the two basis classes for S3457 have different corrections.

For nonzero $x$ in the permitted disk, divide the combined height difference by $x$. Its value modulo the working prime has two descriptions. Quadraticity on the Mordell–Weil groups gives the global coefficients, and variation along the common line gives the local ones. For S3457 these yield

$$
57-2\cdot59\equiv22,\qquad 27-2\cdot27\equiv56\pmod{83}.
$$

They must be equal. The estimate in §6 works uniformly at every depth, including points arbitrarily close to zero. The same comparison gives the last numerical column of the table.

## Reproduction

From this directory use Python 3.11 or later with assertions enabled. The quick checks use the standard library. The additional checks use a Python environment with SageMath 10.10 and its GAP executable on the search path, and Lean 4.36.0 with the standard library. The shell script compares each new transcript with its saved counterpart and stops on a difference.

~~~sh
sh verify.sh quick
sh verify.sh sage
sh verify.sh full
~~~

Set `PYTHON`, `SAGE_PYTHON` and `LEAN` to the respective executable paths if they are outside the search path. To rebuild the paper, run `tectonic quadratic.tex`.

* [Anchor arithmetic](anchors.py), [two-descent](selmer.py) and [sieve](sieve.py) verify the rank bounds and residue restrictions. The [witness packet](packet.json) supplies local points. The rank check needs no assertion of completeness about the search which found them. The arithmetic includes a negative control for the dyadic witnesses.
* [Local argument](LOCAL.md), [corrections](corrections.py), [height calculation](height.py) and [four further inputs](orbit_check.py) cover the calculations in §§4–8. The [dual-number calculation](jets83.log) and [mixed translation](direct.py) check the S3457 coefficient in different ways.
* The [SageMath sieve](sage_sieve.py) and [Mumford calculation](mumford_check.py) use the underlying input data. The latter computes the corrections before opening the reference table and avoids the Kummer formula tables. See the [independent derivation](MUMFORD.md), [five-case results](FAMILY.md) and [S3457 transcript](mumford_check.log). The additional [39 working primes](primes.log) share inputs. Only 83 is needed for Theorem 1.
* [Lean transcript](lean.log) and [four additional transcripts](orbit_lean.log) give the theorem types and axiom reports. Lean checks the incompatibility of the final supplied congruences. The obstruction theorems use `propext` and `Quot.sound`. The numerical residue lemmas use no axioms. The sieve, descent, geometry and uniform estimates are outside Lean.
* The [final comparison](conclusions.log) enumerates the solutions of the five linear systems. It matches the coefficients against the two arithmetic runs and the types printed by Lean, and checks the English and Russian result tables.
* To audit the formula tables, save the files [biquadratic.forms](https://people.maths.ox.ac.uk/flynn/genus2/kummer/biquadratic.forms) and [duplication](https://people.maths.ox.ac.uk/flynn/genus2/kummer/duplication) as `flynn.biquadratic.forms` and `flynn.duplication` in a separate directory. Set `D` to that directory. The programs check the source digests and read polynomials as data.

~~~sh
python3 -B check_flynn.py "$D"
python3 -B boundary_identity.py "$D"
for h in 3 7 9 11
do
    python3 -B orbit_check.py "$h" "$D"
done
~~~

The [symbolic boundary calculation](boundary_identity.log) works over the integers. The quick check also verifies the quartic at five distinct arguments in each of 95 boundary residue fields, counting places separately for each model.

## Relation to earlier work

S3457 was the remaining entry in the [earlier table](comparison/results.csv). The [comparison](comparison/check.log) includes that table and the [rows](comparison/rows.json) from rStation [paper 222](https://rstation.ai/problems/diophantine_septuple/papers/222) and [paper 224](https://rstation.ai/problems/diophantine_septuple/papers/224). The four additional inputs are pairwise inequivalent under projective changes of the six branch points and have no match in these lists. This comparison does not establish priority, nor does it test isogenies or all published examples.

The proof uses the split descent of Schaefer and Stoll, [Flynn's addition laws](https://people.maths.ox.ac.uk/flynn/genus2/kummer/), the finite corrections of Müller and Stoll for [genus two](https://arxiv.org/abs/1603.00640) and [elliptic curves](https://arxiv.org/abs/1509.08748), and a height limit related to [Trip's construction](https://arxiv.org/abs/2309.08472). The [earlier descent](https://github.com/qqhgdkktu/mathematical-proofs/tree/7454373e17b3d401d1dff703380e11225e75d04a/tasks/diophantine-septuple/global3457) concerns a different Jacobian. Its next Cassels–Tate pairing and exact rank remain undetermined here.

AI tools assisted with the mathematics, programs and internal checks. This preprint has not undergone external peer review.
