# Checks on the Konavle quartic with label 561

Mikita Aharodni · Technical record of 12 December 2026

The [note](konavle-561.pdf) uses an explicit auxiliary intersection of two
quadrics. The [certificate](certificate.json) has SHA-256
`c5d60f6f9e264d896f92e8b3cddf8a9bb5da943bef8e9ad08ba9414ec0d1d1a7`.
The [execution record](verification.txt) gives the finite computations.
See [reproduction instructions](README.md) for the commands.

## From the data to the sign

1. [verify.py](verify.py) reconstructs the octic field, the coefficients
   in both bases and the pencil of quadrics. It checks the two norm
   equations, tangencies, the coefficient ideals after rescaling, and
   the finite sets of places. For the target quartic there are twelve
   finite witnesses, including every place required by the good reduction
   test. For the auxiliary curve the set has fifteen places. The lists
   refer to different curves.
2. The local root bound is applied to the equation divided by the square
   of the approximate root. This permits negative orders. At all fifteen
   places the first tangent keeps its square class upon lifting, with
   minimum excess one over the required strict bound. The other tangent
   is independent of the lifted coordinate. The real tests use all four
   real embeddings.
3. The first calculation uses PARI's `nfhilbert` and also checks explicit
   conic points to the required precision at all three places over 2.
   After removing square factors the error orders are 7, 10 and 12.
   The corresponding partial derivatives in the indicated variables
   have orders 2, 2 and 4. Thus each congruence lifts.
4. [independent.py](independent.py) reconstructs the parametrization in
   coordinates, checks the polynomial identities and recomputes the
   support. It uses the residue-field formula at odd places. Over 2 it
   tests primitive conic solutions modulo the uniformizer to the power
   $2e+3$, where $e$ is the order of 2. In a primitive triple at least one of the two input
   coordinates is a unit. Normalize this coordinate to one. The derivative
   there has order at most $e+1$. This computation uses no Hilbert-symbol
   routine. Both implementations use SageMath 10.10 and share its
   number-field arithmetic and the input witnesses.
5. The two computations give identical signs. The unit $c$ matters at
   only two odd places with odd order of the tangent product. At the
   first its residue is 1. At the second, above 17, the order is $-1$,
   the residue is 3, and $3^8\equiv-1\pmod{17}$. The normalized product
   is $-1$. The argument in §§2–3 of the note would force product $+1$
   for a global point.

An independent internal review reconstructed the divisor argument, checked
the orders at the dyadic places directly and recomputed the finite symbols
without `nfhilbert`. It also compared the displayed numbers with the
certificate and read the Lean hypotheses. It used the same arithmetic
backend. AI tools assisted in this review. No external peer review is
claimed.

## Provenance and falsification tests

The target comes from word 32, with packed value 999424. The auxiliary
curve comes from word 4, with packed value 33819156. [bridge.py](bridge.py)
compares both with the revision 14 descent data and verifies both square
rescalings. It is optional for Theorem 1. The proof checks the exhibited
elements directly. It needs neither completeness of the search for
tangents nor an assumption about a class group computed in that search.

[negative.py](negative.py) accepts the original arithmetic data and
rejects seven altered copies. The changes affect the first norm equation,
a missing place, a duplicate place, each of the two local lifts, a tangent
scale and a real embedding. These tests exercise the mathematical checks
in the second program, which does not presuppose the input hash.

## Formal and mathematical scope

The [Lean report](lean-audit.txt) covers 29 statements in `Residual.lean`,
14 in `Obstruction.lean` and 11 in [Cover561.lean](Cover561.lean).
[check_lean.py](check_lean.py) verifies the imported source hashes, builds
the files with Lean 4.36.0 and inspects the dependency report of each
theorem. The only allowed axioms are `propext`, `Quot.sound` and
`Classical.choice`.

The formal argument checks the packed row, finite residue and parity
calculations and the conditional implications. In particular
`exclude561` assumes the arithmetic interpretation in `represents` and
reciprocity in `LocalData`. The joint theorem `only4096` also assumes the
corresponding input for 769 and the filter on 849. The geometric proof,
the identification of the Kummer classes, the realization of the
abstract groups, and the number-field computations stand outside Lean.

The unconditional result concerns the specified quartic and Kummer class.
Applying it to a specialization requires the earlier source congruence,
assignment of twists and Kummer inclusion. Under those hypotheses and
the separate input on 849, words 32, 80 and 112 on 4096 remain necessary
alternatives. No claim is made that any one of them suffices to construct
a rational Diophantine septuple.
