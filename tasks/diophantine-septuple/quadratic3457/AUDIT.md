# Audit of the five quadratic height comparisons

**Mikita Aharodni** · 16 December 2026 · Verification record

This is an internal, AI-assisted audit of the [preprint](quadratic.pdf). It records separate derivations and executable checks. The study has not had an external expert review. All five claims concern fixed inputs.

## Tests and dependencies

| Claim | Main check | Separate check | Shared inputs and limits |
| --- | --- | --- | --- |
| The anchor group and the admissible residues have the stated form. | [Anchor verifier](anchors.py), [sieve](sieve.py) | [SageMath group operations](sage_sieve.py), [generator check](mumford_check.py) | The triples and residue witnesses are shared. The proof of the lifting implication is in §3. |
| The five-factor group has rank two. | [Localization and intersection](selmer.py) | [Hilbert symbol equations and tangent spaces](MUMFORD.md) | The local abscissae are shared. Two-descent supplies an upper bound and the determinant gives the lower bound. |
| The finite corrections cancel on the permitted abscissae. | [Depth and collision tests](orbit_check.py) | [Symbolic identity](boundary_identity.py) and the separate SageMath sieve | Sections 5 and 8 supply the implication for all rational candidates. The symbolic test uses the same published quartic. |
| The heights give different coefficients. | [Kummer arithmetic](height.py), [slopes](slopes.py) | [Mumford arithmetic](mumford_check.py), with [results for all five inputs](FAMILY.md) | Both use the same curves and normalization. Computing the corrections again does not check the general height theorem. |
| There is no exceptional depth. | Uniform estimate in §6 | [Five depths for S3457](deep.py) | The finite tests alone say nothing about subsequent depths. The estimate after division by the parameter is essential. |
| The displayed arithmetic agrees with the checked statements. | [Lean for S3457](lean.log), [Lean for four more cases](orbit_lean.log) | [Direct enumeration and comparison](conclusions.py) | Both take the logarithms, heights and local derivatives as inputs. |

The five two-by-two logarithm matrices have determinants 9, 56, 22, 46 and 5 in index order, all nonzero in their respective residue fields. The [end-to-end comparison](conclusions.log) reads both families of calculation logs and the printed Lean types. It enumerates the solutions to the linear systems, recomputes the two combined values, and checks the result tables. Use `sh verify.sh full` to regenerate the underlying arithmetic and Lean transcripts before comparing them. The equality tests for the printed types are sensitive to formatting, so the Lean release is pinned.

## Failure cases examined

1. The first attempted simplification of the local argument would allow every point of the five-factor curve. For S3457, $D_1$ has zero correction at 5 whereas $D_0$ has correction $8/5$. The argument in §5 uses the restrictions from the sixth condition.
2. Strict inequalities are insufficient in the additional cases. The counts at equality are 0, 23, 30 and 42 for indices 3, 7, 9 and 11. The reduced quintic has a quadruple root. The [quartic identity](boundary_identity.log) implies primitivity of duplication there. The conclusion uses [Müller and Stoll, Theorem 3.10](https://arxiv.org/pdf/1603.00640#page=13).
3. At 97 for index 9 one entry has valuation −2. The colliding entries are units. Their difference has valuation one and the root at the base abscissa is simple. At 43 for index 11 two pairs collide. This place belongs to the strict test. The seed 937 for index 11 leaves the two signed classes and its period is 12. The [transcript](v11/check.log) lists 73 simple collisions, 42 boundary places and eight strict checks including the working prime.
4. The [main verifier](verification.log) rejects a duplicate dyadic witness and the loss of the first sieve witness. A separate control changes one local derivative by one in each case and checks that the new hypothesis no longer matches the printed Lean statement. This control tests the connection between the coefficients and the formal statements.

## What remains outside the certificate

The mathematical argument depends on the referenced results in descent and local heights and on the proofs of the formal estimates in the paper. No machine-checked proof of these arguments is claimed. The 39 selected primes for S3457 are consistency tests with shared data. These tests do not imply a uniform statement for the elliptic family. The six-factor Jacobian and its next pairing are separate questions.
