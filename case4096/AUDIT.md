# Arithmetic and proof checks for cover 4096

Mikita Aharodni · Technical record of 12 December 2026

The [six-page note](konavle-4096.pdf) uses two intersections of quadrics
to test three classes. The [certificate](certificate.json) has SHA-256
`7a53f644c2649e4cff74bd0aa73fd8a57e661a836bbcef7c4ef23afc03f39ef3`.
The [transcripts](verification.txt) use the column order 80, 32, 112.
See the [instructions](README.md) for reproduction.

## Field, coefficients and local points

Both SageMath programs reconstruct the field, its four real embeddings
and the three coefficients in the power basis of the earlier descent.
The first uses the table of numerators on page 1. The second reconstructs
the last coefficient from the first two and a square. Each target has
16 distinct finite witnesses, hence 48 lifts altogether. Both
implementations compare sets of prime ideals and verify the strict
Hensel inequalities. The proof for all remaining places uses smooth
reduction and the Hasse–Weil bound.

The three leading coefficients have norms 1, 645529 and 645529.
Their nonsquareness follows from the residues above 5. For the other
axis the second computation finds order 9 for each constant coefficient
at the prime of norm 9. This also proves that the three classes stay
nontrivial after adjoining a square root of the element $H$ of §1.

For the auxiliary curves the computations check both norm equations,
the gradients, all entries of the pencil and the exceptional supports.
There are 21 finite places for A and 18 for B. The tangent coefficient
ideals have norms 29296875 and 25 on A, and 38532 and 3 on B. Their
prime factors are all on the appropriate list. At real embeddings
the signs in `real` describe $d$ and the two factors $b_0\pm b_1\sqrt H$,
in increasing order of the real roots of the field polynomial. A bit
of one denotes a positive value. The real points need not belong to
the parametrization used for the finite places.

## Recalculation of the local signs

[verify.py](verify.py) reconstructs the quadratic forms as matrices,
checks the determinant of their pencil and verifies the elliptic
equation on the parametrized chart. It calls PARI's `nfhilbert` and also
checks explicit dyadic conic witnesses. The error orders in §5 are

| Curve | Ramification index | 80 | 32 | 112 | Required minimum |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 2 | 7 | 8 | 9 | 7 |
| A | 2 | 10 | 10 | 10 | 7 |
| A | 4 | 11 | 15 | 12 | 11 |
| B | 2 | 8 | 7 | 7 | 7 |
| B | 2 | 7 | 9 | 7 | 7 |
| B | 4 | 11 | 11 | 12 | 11 |

[independent.py](independent.py) is a separate implementation in
coordinates. It computes the odd symbols by the tame formula and the
quadratic character in the full residue field. At the dyadic places
it counts primitive solutions up to unit scaling modulo the uniformizer
to the power $2e+1$. With both coefficients units, either $y$ is a unit
or $z$ is a unit with $y$ a nonunit. The two charts give a total of 64,
96 and 1024 solutions in file order for each of the six combinations.
The derivative in the normalized coordinate has order $e$, so this
precision suffices. The two programs share the certificate and the
number-field arithmetic in SageMath 10.10. The second uses no
Hilbert-symbol routine.

The exceptional nonunit case above 645529 is essential. The sampled
values of the two tangent products have order zero and residues
$260683^2$ and $272856^2$. The only negative signs occur at the
degree-two and degree-four places over 5, respectively. In the first
residue field the three leading coefficients reduce to
$4\theta+4,2\theta+2,2\theta$. In the second they reduce to
$2\theta^3+3\theta^2,\theta^3,\theta^3+\theta+3$. The field norms
and the resulting signs agree with the table in the paper.

The [fault tests](negative.py) accept the supplied data and reject
eleven damaged copies. Tests include changes to a target coefficient,
the list of curves, primes, a norm equation, local lifts, a tangent
scale and real signs. These are arithmetic checks independent of a
file digest.

## Descent data and proof scope

[bridge.py](bridge.py) checks SHA-256
`8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041`
on revision 14 before reading the four input tables. It verifies all
128 words against the four local cosets. It also checks the correction
generators for all three targets and the two square rescalings for each
auxiliary curve. The norm equations and tangent scales are supplied as
explicit witnesses. Verification requires no assumption that a search
for such witnesses was complete.

[Cover4096.lean](Cover4096.lean) adds 38 statements. The [audit](lean-audit.txt)
rebuilds the three imported sources and the new file with Lean 4.36.0.
All 92 statements have an axiom report. The allowed axioms are
`propext`, `Quot.sound` and `Classical.choice`. The [table comparison](compare_tables.py)
checks the 24 numerator entries after rescaling, 39 orders and 18 sets
of dyadic digits and conics against the SageMath source.

* `Five.norms`, `Two.dyadic_congruences` and `local_table` check finite
  calculations. The identification of the residue fields, orders
  and uniformizer digits with the number-field data is external.
* `no_global_points` assumes the norm implication for the given
  predicate. The divisor argument, Hensel lifting and reciprocity
  are mathematical inputs. There is no Lean theorem computing
  the points of these curves directly from the field polynomial.
* `rank_bound` checks the counting argument under the supplied
  closure, exclusion and cardinality assumptions. The Kummer
  inclusion and the Mordell–Weil interpretation remain external.
* `only849` applies the three local obstructions with the earlier
  abstract descent hypotheses. It leaves 849, word 32. The theorem
  `four_covers` additionally uses `filter849`. It applies to these
  four covers under the given assumptions.

The internal review also checked the two projections, the divisor
class of their tangent product and the passage from a point on the
target to a constant times a norm. This was an AI-assisted review.
The work has not undergone external peer review. No conclusion about
arbitrary rational Diophantine septuples follows.
