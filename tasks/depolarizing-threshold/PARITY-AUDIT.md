# Verification of the three-use parity threshold

Mikita Aharodni · 14 December 2026 · [Preprint](reports/three-use-parity-en.pdf) · [Reproduction](README.md#reproduction)

## What is established

The lower witness at total Pauli error **0.22139222157712458061741315580171** is a finite integer inequality. The passage to positive unassisted quantum capacity uses [Goel, Sections 2–3](https://github.com/david44hello/paper_depolarizing-capacity-quadratic-criterion/blob/a2293a937630467c832501e0b6d46089a644467e/paper_S013_v1.04.tex#L240-L335) and [Yu, Lemma 1](https://zenodo.org/records/25136214). These preprints supply the analytical extraction of a Gaussian mode, the positive input and the finite-block implication. Our work uses the sufficient direction only. The coding theorem and entropy continuity are external results.

The exact optimum is for the quadratic test on **three uses** with the **first ray of definite parity in a local basis**. In the proof the test operator may be any complex matrix. Requiring it to be Hermitian would preclude a strict violation. There is no proof here that all three-qubit states can be reduced to the parity class. There is no upper bound below one quarter on the unrestricted capacity threshold.

## Recalculations

The primary and alternative implementations use different bases and interpolation formulas. The alternative calculation started from the quadratic form, using products of real Pauli matrices. It did not use sampled determinant values or input polynomials from the first calculation. Both use FLINT and share the same analytical criterion. Agreement does not rule out common mathematical or software errors.

| Program in audit/ | Calculation and acceptance condition | Archived output |
|---|---|---|
| [transition.py](audit/transition.py) | Three bit updates on two outer products. Positive denominator, strict margin between 1.5532 and 1.5533 times 10⁻³² at the lower endpoint. Negative sign for the *same* matrix at the upper endpoint. | [Integer totals](evidence/transition.txt) |
| [parity.py](audit/parity.py) | All 63 anchor minors, 1,239 determinant pairs, square-node Newton interpolation, four off-grid checks, four exterior regions and four completions of squares. | [Seven polynomial digests](evidence/parity.txt) |
| [pauli.py --full](audit/pauli.py) | Pauli products, inverse Vandermonde weights and exact rescaling. Both primitive polynomials agree coefficient by coefficient as checked by SHA-256. The same program solves the rational test for the pair in Goel §6.6. | [Alternative reconstruction](evidence/pauli.txt) |
| [curvature.py](audit/curvature.py) | Arb at 224 bits on the entire four-variable box. The residual block is positive definite, the noise derivative exceeds 20 and the Hessian exceeds 0.03 times the identity. Both endpoint probes pass. | [Bound checks](evidence/curvature.txt) |
| [coordinates.py](audit/coordinates.py) | Matrix units, a contrast basis on entries one bit apart, 256-bit intervals, right preconditioning. A wider noise interval is used for the Hessian. | [Enclosures and positive lower endpoints](evidence/coordinates.txt) |
| [algebraic.py](audit/algebraic.py) | Ten Pauli orbits. Exact discriminant, one root on the squared interval and irreducibility modulo 47. The negative field norm doubles the degree from 87 to 174. | [Elimination](evidence/algebraic.txt) · [H](evidence/H.txt) |
| [orbits.py](audit/orbits.py) | Ten matrix-unit orbits, fraction-free Bareiss determinant, and 181 Sylvester determinants for the degree-at-most-180 discriminant. | [Polynomial identity](evidence/orbits.txt) |
| [check_repetition.py](audit/check_repetition.py) | Feasible rational maximizers, supporting planes and exact radical comparisons for lengths 1 through 25. Extension composition proves the statement for every larger length. | [Layer cutoffs and signs](evidence/repetition.txt) |
| [parity.py --coarse](audit/parity.py) | An additional integer-only upper check at 0.221392221577124581 over the full parity class. It bypasses the small-box argument, with a weaker endpoint. | [Coarser certificate](evidence/parity-coarse.txt) |

For a homogeneous polynomial the digest uses the decimal integer coefficients in lexicographically increasing exponent tuples, each followed by one LF. For H the coefficients run from degree zero through 87. The [driver](audit/certificate.py) regenerates all nine calculations, checks the logs and verifies the H coefficient file. Printed interval widths may vary with the platform. The acceptance inequalities are checked before rounding.

## Formal scope

The [six new declarations](formal/Transition.lean) are checked with Lean 4.36.0. Kernel reduction computes the gain and cost from the vectors, matrix and channel updates. The [axiom transcript](evidence/transition-axioms.txt) reports no axiom for the visibility identity and only propositional extensionality for the other five declarations. No theorem invokes a native decision oracle. The [tests](tests/test_transition.py) compare the data in Lean with the Python inputs, transpose the witness as a negative control and check the arithmetic in another basis.

Across the two notes the audit covers 38 declarations. The four original files and their scope are documented [separately](AUDIT.md). The full proof of the parity optimum uses exact integer and polynomial computations, rigorous interval arithmetic and mathematical arguments outside Lean. It does not follow from the six declarations alone. Independent AI-assisted technical checks included rebuilding the matrices, challenging the phase reduction, checking the cofactor and inertia arguments, and repeating the calculations. There has been no external peer review.
