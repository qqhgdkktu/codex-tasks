# A numerator bound for a seventh rational Diophantine entry

**Mikita Aharodni · 13 December 2026 · Research note for technical review**

Can a rational Diophantine sextuple be extended to a septuple? For the specific sextuple S3457, every nonzero extension in lowest terms must have a numerator divisible by 168838788833 and of absolute value **greater than 57862070734444345373810963**. The denominator is unrestricted. The existence of a rational Diophantine 7-tuple remains open.

[Preprint](last-pair.pdf) · [LaTeX](last-pair.tex) · [По-русски](RESULT-RU.md) · [Reproduction archive](last-pair-reproduction.zip?raw=true) · [Checksums](SHA256SUMS) · [Second calculation](audit/S3457-AUDIT.md)

Run the commands below from the root of the extracted reproduction archive. It contains the directory layout, inputs and recorded results used for this paper.

## Problem and results

Seven distinct nonzero rationals must satisfy all 21 conditions that one plus a pairwise product is a rational square. Both signs and the zero square are allowed. See [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf) and [FrontierMath](https://epoch.ai/frontiermath/open-problems/diophantine-septuple).

- **Theorem 1** concerns [one sextuple](audit/S3457.csv) from [rStation 191 v2](https://rstation.ai/problems/diophantine_septuple/papers/191). A prime divisibility argument suggested by [the triangular D(n) problem in Cinna Davis’s collection](https://github.com/1337isnot1337/solved-conjectures/blob/a3ea224967052293e011aef4a379d6dfd847c0f2/results/filipin-fujita-jurasic-triangular-dn-quadruples/PROOF.md) is combined with a rational parametrization and a Euclidean lattice search. The [original conjecture](https://arxiv.org/abs/2611.25270) concerns positive integers and triangular numbers. Its asserted resolution is not an input here.
- **Theorem 2** proves that a root of the regular-fifth polynomial satisfies all four new square conditions. It handles zero radicands and the linear case where the product of the four entries is one. An actual fifth member must still be distinct and nonzero.
- **Theorem 3** excludes a seven-clique among 143,546 specified rational numbers. The set is closed under five stated rules when every new member has to extend a full five-clique. The rules miss 110 known incidences between a five-set and its sixth member.
- **Theorem 4** distinguishes at least three of the 21 possible pair markings of any septuple from the five regularity profiles observed on the 92 failed pairs of [rStation 155 v1](https://rstation.ai/problems/diophantine_septuple/papers/155). The count is sharp for abstract graphs. It is not a classification of rational examples.

## Reproduction

Run from the root of the extracted archive with assertions enabled. Use Python 3.11 or later, a C++17 compiler supporting 128-bit integers, and Lean 4.36.0. The first calculation works offline without GMP, Mathlib or external data.

```sh
shasum -a 256 -c SHA256SUMS
sh last-pair/fixed.sh
lean last-pair/LastPair.lean > square-check.log
lean last-pair/SlopeTables.lean > slope-check.log
cmp square-check.log logs/lean.log
cmp slope-check.log logs/table.log
```

[First calculation](euclid.cpp) and [second calculation](audit/s3457.cpp) each cover 41,287,680 classes, with the same survivor counts. The control deletes −27/20, recomputes permissible slopes on the smaller set using fewer primes and recovers precisely −27/20. [Local square tests](residues.py) generate the inputs. The control and main calculations use the same formulas. No other sextuple inherits the numerical bound from this test.

For the graph replay, Python must also have gmpy2. Installations with GMP outside the compiler search path can set CPPFLAGS and LDFLAGS. The script downloads the two pinned CSV supplements by default, or accepts an existing directory containing bank.csv and census.csv. It leaves large intermediates in a fresh replay directory.

```sh
sh last-pair/catalogue.sh
# Offline alternative with the two verified source tables
sh last-pair/catalogue.sh /path/to/data
```

[Data loader](../general/data.py) verifies both CSV hashes, every seed sextuple and the unique failed pair of each seven-set. [Python enumeration](pairs.py) screens all pairs by finite fields and uses integer square roots. The [GMP replay](replay.cpp) reconstructs the edge list using different composite moduli, sign symmetry and exact square tests. A [second root calculation](audit/recheck.py) uses polynomial interpolation for all five-cliques in both signs.

## Evidence

- [Prime screen](tables/screen.csv) · [Local tables](logs/sieve.in) · [Remainder counts](logs/sieve.log) · [Farey counts and control](audit/s3457.log)
- [Graph counts](logs/inverse/run.log) · [C++ comparison](logs/inverse/replay.log) · [Last square tests](tables/last.csv) · [Profiles](tables/profiles.csv)
- [Five-sets](tables/bases.txt) · [Extension counts](logs/closure.log) · [Independent replay](logs/recheck.log) · [All labelled graphs](logs/graphs.log)
- [Square completion in Lean](LastPair.lean) · [Slopes in Lean](SlopeTables.lean) · [Axiom reports](logs/lean.log) and [tables](logs/table.log)

In bases.txt the five indices precede the first vertical bar. The middle field lists all sixth entries in the graph. The last field records which sizes generate each entry, with 45 grouping the two regular formulas. Indices are zero-based in the signed vertex file generated by pairs.py. Each absolute value appears positive first, then negative. In profiles.csv the support indices are one-based in the ordered five-set after removing the failing endpoints.

AI tools assisted with analysis, implementation, cross-checks and writing. The two Lean files check 35 declarations. They do not formalize the full finite searches, the lattice coverage proof or the profile theorem. This note has not received external peer review.
