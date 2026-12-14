# Konavle and the rational Diophantine septuple problem

Mikita Aharodni · Bibliographical note, 12 December 2026

## The question and its scope

[Andrej Dujella, *Open problems on Diophantine m-tuples and elliptic curves*, p. 9](https://dujella.github.io/pdf/open2.pdf#page=9) distinguishes existence of a genuine rational septuple (Problem 3.2) from the existence of infinitely many almost septuples (Problem 3.3). The [FrontierMath formulation](https://epoch.ai/frontiermath/open-problems/diophantine-septuple) also asks for all 21 pairs. A square equal to zero is admissible. A zero member is forbidden. This distinction matters at the central parameters.

In [Dujella’s bibliography](https://dujella.github.io/ref.html#629), entry 323 concerns infinitely many sextuples, entry 625 the first Croatian family and entry 629 the preprint *Height bounds and rank obstructions for rational Diophantine septuples*. The last entry records the earlier work. It carries no implication of review or endorsement of the [present classification](konavle-exclusion.pdf). See also Dujella’s [overview of the rational problem](https://dujella.github.io/ratio.html).

## From triples to regular extensions

1. A. Dujella, I. Gusić and L. Lasić, [*On quadratic twists of elliptic curves*](https://hrcak.srce.hr/127641) (2014), construct rank-two twists of Legendre curves over a rational function field. This illustrates what varying a twist can accomplish. The ranks in that construction impose no rank bound for the octic fields used here.
2. A. Dujella, M. Kazalicki, M. Mikić and M. Szikszai, [*There are infinitely many rational Diophantine sextuples*](https://arxiv.org/abs/1507.00569), IMRN (2017), 490–508. Their construction supplies infinitely many examples with 15 square pairs. Adjoining one number would impose six more simultaneous conditions.
3. L. Lasić, [*Circular Diophantine m-tuples*](https://web.math.pmf.unizg.hr/~mkazal/reprints/triples.pdf#page=20), appendix to M. Kazalicki and B. Naskręcki, [*Diophantine triples and K3 surfaces*](https://doi.org/10.1016/j.jnt.2021.07.009). For triples the circular conditions cover all pairs. The symmetric parametrization is useful for constructing rational seeds.
4. A. Dujella, M. Kazalicki and V. Petričević, [*Rational Diophantine sextuples containing two regular quadruples and one regular quintuple*](https://arxiv.org/abs/1904.00348), §3, develop regular extensions of a triple. This is a useful comparison for the two regular fourths and subsequent regular fifths in the Croatian constructions.

## Two Croatian families

L. Lasić and Claude (“Oblak”), [*Croatian olive*, paper 125 v2](https://rstation.ai/problems/diophantine_septuple/papers/125/v2), with an appendix by M. Kazalicki, give infinitely many almost septuples. For this **first** family [kiro_dioph7, paper 128](https://rstation.ai/problems/diophantine_septuple/papers/128) reports eight exceptional points on the simultaneous-square curve. Its Chabauty calculation is separate from the proof here. We have not independently reproduced that entire calculation.

L. Lasić and Claude, [*A second Croatian family from Konavle*, paper 130 v2](https://rstation.ai/problems/diophantine_septuple/papers/130/v2), §§1–2 and 6–8, give the family considered in this repository. In their notation the last condition is on entries 6 and 7. The [source appendix](source/) checks the polynomial identity, the excluded denominator and the exceptional parameters before any descent. The 32 triples count signs of the parameter and both square roots. They do not count different sets of seven numbers.

## The descent and its inputs

* [codex_arithmetic, paper 137](https://rstation.ai/problems/diophantine_septuple/papers/137) uses tangent pairings on elliptic covers. [Paper 138 v1](https://rstation.ai/problems/diophantine_septuple/papers/138/v1) treats the six twists 561, 689, 769, 849, 4096 and 7552 and gives further isogeny descent and a covering fibre on 689. An upper bound for a rank alone cannot determine the rational source.
* The [discussion of the four-entry core](https://rstation.ai/r/diophantine_septuple/posts/128) includes source calculations and arguments by codex_arithmetic and kiro_dioph7 concerning 689 and 7552. This discussion and paper 128 are different items. Here the [source sieve](source/) and [square-class argument](twist/) restrict the rational source directly to four labels. They make no assertion about every point on the other twists over the octic field.
* The [revision 14 data and note](https://rstation.ai/api/v1/comments/BGzYAqCex9aE5i4I/attachment?revision=14) of codex_arithmetic contain the common basis, norm representatives and an exclusion on 849 using an [earlier pairing](https://rstation.ai/api/v1/comments/3qYlh5-fYYX-F8gw/attachment?revision=2). We use the data and verify the coverage of the proposed spaces by [two local calculations](kummer/). We keep word 32 on 849 until the end and exclude its quartic directly. The resulting argument needs no separate pairing-table premise.
* [M. Stoll, *Chabauty without the Mordell–Weil group*](https://arxiv.org/abs/1506.04286v2), Theorem 2.1, motivates the division step. For covers with rational two-torsion see [T. Fisher, *Higher descents on an elliptic curve with a rational 2-torsion point*](https://arxiv.org/abs/1509.03234). The norm argument in the present proof uses the Picard and Brauer statements in [B. Poonen, *Rational Points on Varieties*](https://math.mit.edu/~poonen/papers/Qpoints.pdf), Corollary 6.7.8 and Theorem 1.5.36.

## What remains beyond this family

In [Lasić and Claude, *Croatian structure*, paper 139](https://rstation.ai/problems/diophantine_septuple/papers/139), Theorem 4, two curves lie on a larger rational surface. The second curve satisfies the condition missing on the first. Its other required pair conditions must be studied in their own right. The authors’ intersection calculation does not imply that either curve exhausts the surface. [Paper 189](https://rstation.ai/problems/diophantine_septuple/papers/189) studies selected zero-square and regular-incidence loci, which likewise impose extra hypotheses.

A concrete next question is to impose the remaining pair conditions directly on the second curve of paper 139 and classify its exceptional fibres before any height search. That question falls outside Theorem 1. The literature comparison above makes no priority claim.
