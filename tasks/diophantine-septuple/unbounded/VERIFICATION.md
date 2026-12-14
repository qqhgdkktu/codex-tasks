# Verification record for the sextuple extension calculations

Mikita Aharodni · 13 December 2026

The [research note](extensions.pdf) covers 67 specified inputs. The [results table](results.csv) lists 66 exclusions and one open case, S3457. The evidence applies to these inputs and the stated orbit family.

## Reproduction

The [archive](extensions.zip) was extracted to a fresh directory. All 225 entries in its internal SHA-256 manifest matched. The main verification command completed with Python, SageMath 10.10, PARI/GP 2.17.4 and Lean 4.36.0. All 18 output files and the console summary matched the archived versions byte for byte. The full census run also matched the archived log. The external census CSV was pinned by SHA-256 and checked both from a local copy and from the [original supplement](https://rstation.ai/problems/diophantine_septuple/papers/191). The [manifest](SHA256SUMS) covers the 225 files in the reproduction archive apart from the manifest itself. The archive and this verification record are distributed separately.

## Arithmetic and limits

- All 65 rows of Table 1 were reconciled with the identifiers, direct-descent markers and numeric columns of the computation. A further pass checked the global rank bounds, including the 56 nontrivial pairings. The minimum precision margin in this group was 38 valuation units after square stability.
- For S4133 the five-factor model uses a different Selmer basis. The pairing product was −1 for all four hyperplanes, with a minimum margin of 66. Point counts by norms and a Padé computation of divisor orders independently returned 920 at 127 and 30 and 150 at 139. These are the orders used on page 15.
- For S3457 the two orders of the six entries gave trivial pairing products. The lower bound one and the upper bound three for the six-factor Jacobian remain distinct. All six five-factor Jacobians have rank at least two by two separate tests.
- Among 65,536 square classes, 31 rank bounds use PARI on two models with the same underlying algorithm. The 85 checked Lean declarations include finite and algebraic statements. They do not prove the full mathematical argument.

The checks are computational and include AI-assisted work. No external peer review is claimed.
