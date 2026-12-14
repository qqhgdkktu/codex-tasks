# Verification of the S3457 note

Mikita Aharodni · 14 December 2026 · [Paper](orbits.pdf) · [Reproduction](README.md) · [Log](logs/full.txt)

**Scope.** The calculations establish necessary conditions, a classification of marked torsion events and a limitation of a proposed argument. The existence of a rational seventh entry for S3457 is unresolved. The additional 21 questions concern the torsion subgroup of the whole curve. They do not refer to the order of the already classified marked point.

## Checks and dependencies

The exact input is [one CSV row](S3457.csv). [The earlier rank-one calculation](https://github.com/qqhgdkktu/codex-tasks/tree/ca919c6c2d67300aceaaf2d32e0d038e000684c7/tasks/diophantine-septuple/unbounded) supplies the choice of elliptic generator and canonical-height bounds. The files [base/verify.py](base/verify.py), [base/cert.json](base/cert.json) and [base/directions.py](base/directions.py) are unchanged copies from that package. Its older height bound in the log is a dependency check. The new exponents appear on the three final replay lines for their respective values of h.

- [Integer-polynomial verification](check.py) and [Sage division polynomials](sage_verify.py) give the same SHA-256 digest for the sorted 3,611 nonzero rational roots, including collisions. The earlier calculation included zero. Dropping it and admitting three order-six values accounts for the change from 3,609. Among the 3,539 nondegenerate values there are 1,421 order-three incidences, 2,162 of order four and three of order six. A value may have several incidences.
- [C++](lift.cpp) and [Python](replay.py) repeat 11,547, 6,169 and 6,904 lifting tests in two coordinate systems. They share the input certificates. Each checks that the listed period annihilates the point and divides the enlarged modulus. The Python path also verifies the size comparisons. The negative control replaces the first lift of the third certificate by an insufficient test and must be rejected.
- [Divisibility and geometry](consequences.py) checks all 12,201 primes up to 130,468. The 12,196 good-prime annihilators are checked by multiplication and separately by PARI in [sage_groups.py](sage_groups.py). The five small-prime depths come from exact characteristic-zero arithmetic. The same programs check the branch fields, projective stabilizers and 20 examples, including the displayed 9P example.
- [Rational torsion](groups.py) treats good reduction, two coalescing labels, and scaled triples separately. The scaled curve with a rational 3-division abscissa needs the extra descent for the square class 15. Both the four-class calculation and a PARI rank calculation on the auxiliary elliptic curve give rank zero. A rational abscissa alone does not ensure a rational ordinate. This hypothesis was made explicit after the independent review.
- [Residue and rank checks](disks.py) give the images of global rational points in the indicated residue rings. There are also local points with other reductions. The elliptic lower bounds use reduction maps modulo 5. [Sage](sage_lie.py) repeats the rank check, and [the separate modulo-7 calculation](ranks7.py) finds the same lower bounds on all 35 factors. Neither calculation gives exact global ranks for these factors in general.
- [Translated divisors](tangent.py), [Sage over the 83-adics](sage_lie.py) and [Padé approximation](pade83.py) give the same 13 normalized directions. The Padé computation is supplied the proposed annihilators. Sage separately checks the exact orders in the finite groups. The six determinants are 4, 48, 81, 7, 38 and 55 modulo 83. For the last factor the known direction is (74,73). This leaves open a second direction on that factor.

## Lean 4.36.0

[Orbit.lean](Orbit.lean) imports Std. The kernel checks the two finite evaluations `periods` and `oddResidues` without axioms. The algebraic statements `markedTwist`, `doubledFactor`, `order3Factors`, `tangentAtP` and `sizeProduct` use only `propext`, `Classical.choice` and `Quot.sound`. There is no native evaluation axiom, custom axiom or admitted proof. The code defines explicit modular formulas. Identifying them with the group law and applying the good-reduction argument are written mathematics.

This file does not formalize Mazur's theorem, Faltings's theorem, the rank calculation, the 24,620 lifting tests, the full root enumeration, the formal group, automorphism theorem or the logarithm calculations.

## Independent review

A separate GPT-6.3 Astra Ultra session with a clean context reviewed the argument and ran the checks. The review included a separate period and point-count calculation, a direct comparison with the earlier torsion root set, permutation checks on branch values, and the two independent scripts using reduction modulo 7 and Padé approximation. The revised wording about rational ordinates was rechecked. This was an AI-assisted internal audit. No external referee or peer review is claimed.
