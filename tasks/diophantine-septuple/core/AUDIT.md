# Scope of the independent checks

**Mikita Aharodni · 13 December 2026**

This record distinguishes a mathematical input, an independent implementation and a repetition of the same code. The independent audit used a separate AI-assisted reconstruction. It is not an external peer review.

## Common-triple theorem

The proof assumes the two bounds cited on page 1. The earlier heptagon manuscript and the results it depends on are included under [prior](../heptagon/README.md). [The quartet bound](https://rstation.ai/problems/diophantine_septuple/papers/164) is an external input. The audit checked its statement and applicability. It did not re-establish that paper's proof.

- [Primary enumeration](logs/counts.log) lists 9 and 489 cover orbits for five and six edges. There are none for fewer edges. The local argument allows zero radicands.
- [Independent enumeration](audit_cover.py) orders vertices by degree, constructs the covers independently and uses the first-minimum decomposition of the earlier polyhedral audit. It tested 70,014 sign words with their covers and checked the containment of all integer order vectors in the [653 supplied cells](logs/cells.jsonl). Its [log](logs/audit_cover.log) counts 1,983 surviving pieces with signs. These are not 1,983 disjoint cells.
- [Z3](logs/local_z3.log) and [cvc5](logs/local_cvc5.log) checked the same linear relaxation. A [separate encoding](audit_local.py) obtained the [same case counts](logs/audit_local.log). There were 148 immediate residue contradictions, 477 incompatible systems, 13 separated four-pole cases, one mixed four-pole case and 14 three-pole cases. In the last group the alternatives have multiplicities 12, 1 and 1.
- [SageMath expansions](logs/identities.log) and [Lean types and axioms](logs/lean.log) verify parts of the final comparisons. No custom axiom or proof placeholder occurs in the 15 Lean statements. This does not certify the graph bounds or the complete local argument in Lean.
- A negative test replaced the first cell by a copy of the second, retaining 653 lines. The independent polyhedral audit detected an uncovered three-dimensional piece.

## Elliptic search

[Exact rational arithmetic](logs/small.log) and [SageMath curve arithmetic](logs/as086_sage.log) independently gave the seven seed heights, the determinant of −2, 136 projections, 59 edges, two triangles and the same failed pair for AS086. The [integer sieve](logs/explicit.log) and [PARI](logs/cross.log) agreed on 129 extenders and 237 valid slopes at height 131,072. This bound is specific to one ordered triple.

The [independent signed search](logs/signedcheck.log) verified the 2,760 chart counts. The [graph audit](logs/graph_audit.log) checks every stored large hit but does not prove that a saved log lists every possible edge. The runs over 46,256 census triples and the 92 restricted calibration charts were regenerated, and all four output tables and hit files agreed byte for byte. The [restricted audit](logs/selected.log) rechecks input selection, totals and recorded extra triangles. The additional-direction and division-by-two calculations have [separate](logs/check_extra.log) [checks](logs/check_halves.log).

## Rank certificates

The [primary certificate check](logs/ranks.log) constructs 920 cubic, 460 quartic and 92 genus-two factors. The cubic verifier checks the original generators, exact relations and 566 extra rational points. The quartic verifier implements the chord law over finite fields. For genus two, [polynomial arithmetic](search/newtest/check_jacobian.py) verifies the group orders by direct counts over the field and its quadratic extension, and implements Cantor addition. A deliberately corrupted entry of the first reduction matrix was rejected.

The [independent audit](search/newtest/audit_factors.py) uses good reductions with target groups of order five, a different branch origin for the quartics, and the original nonmonic genus-two equation. Its [matrix log](logs/factors5.log) includes the 30 exact quartic relations. The subgroup ranks agree for all [92 rows](search/newtest/rank-bounds.csv). This establishes lower bounds for the full ranks only. No extrapolation to all quintuples is justified.
