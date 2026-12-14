# Verification of the exact three-use quadratic threshold

Mikita Aharodni · 14 December 2026 · [English paper](reports/three-use-threshold-en.pdf) · [На русском](reports/three-use-threshold.pdf) · [Reproduction](README.md#reproduction)

## The statement and its dependencies

Theorem 1 identifies the threshold for **all** complex three-qubit inputs and output matrices in the quadratic test of [Goel, §2](https://github.com/david44hello/paper_depolarizing-capacity-quadratic-criterion/blob/a2293a937630467c832501e0b6d46089a644467e/paper_S013_v1.04.tex#L240-L275). There is no assumption of definite parity, permutation symmetry, a real wave function or a Hermitian observable. The operator inequality holds at the threshold. A scalar observable always gives equality. The classification of first rays concerns equality with a nonscalar observable.

The proof uses the [preceding paper, Theorem 1 and §§3–5](https://github.com/qqhgdkktu/depolarizing-threshold/blob/3a7869c6a18d6b604e306536a5cefe42f381dd16/reports/three-use-parity-en.pdf) for the value, degree, nonnegativity and equality cases at the two poles. The [nine calculations](PARITY-AUDIT.md) reproduce its computational ingredients. The new argument proves strict positivity away from the poles. The [degree-87 polynomial](evidence/H.txt) and the original rational endpoint witness are unchanged.

The conclusion about the asymptotic capacity uses an additional implication from the preprints of [Goel](https://zenodo.org/records/25162753) and [Yu](https://zenodo.org/records/25136214). Neither this implication nor the quantum coding theorem is needed for the fixed-length optimization or Proposition 4. Whether a longer test works at the three-use threshold remains unresolved.

## Continuous coverage

1. **Coordinates.** [Lemma 2](paper/chamber.tex) represents the input as a superposition of a four-term odd state and its bitwise complement. A signed real singular value decomposition and local gates give a tetrahedron of amplitudes and a direction on a sphere. Complex conjugation and rotations allow the closed positive octant. A single sign change of an odd amplitude can require an imaginary relative phase. The old extremal ray maps to the Y pole.
2. **Angles.** At the parity threshold both polar matrices are positive semidefinite. Equation (13) in the [English paper](paper/unrestricted.tex) handles the cap by a congruence and two nonnegative remainders. For the other directions, adjacent tangent intersections enclose each circular arc. Reflection supplies the exterior endpoints, and the cap supplies the shared endpoint. The 15 cap nodes and 165 other nodes therefore control a continuum by affinity. The exterior control points need not be physical states.
3. **Amplitudes.** At each node a matrix-valued quadratic has ten polarizations on a tetrahedron. Their convex combination gives the matrix at every point. If a mixed coefficient fails the sufficient bound the corresponding edge may be split. Vertex failures, depth overflow or any incomplete cover stop verification. The weight of a leaf is two to the negative depth. These weights sum to one at each node, in addition to the constructive bisection argument.
4. **Strict margin.** The node inequalities hold uniformly between the two rational endpoints. The nonnegative polar remainders are used specifically at the exact parity threshold. After normalizing the input, (17) gives a lower bound proportional to the squared Frobenius norm of the traceless component and to one minus the absolute Y coordinate.

## Two implementations

The following commands run from `tasks/depolarizing-threshold/` with Python 3.12, NumPy 2.3.5 and a C++17 compiler with signed 128-bit integers. The first command is independent of NumPy. The second runs both implementations in a temporary directory.

~~~sh
python audit/run_cover.py --primary
python audit/run_cover.py
~~~

| Check | Pauli products | Matrix units in the Y basis |
|---|---|---|
| Source | [cover.cpp](audit/cover.cpp) | [basis.py](audit/alternative/basis.py) and [triangular.cpp](audit/alternative/triangular.cpp) |
| State dependence | Signed bit masks in (8)–(9) | Apply three channel updates to matrix units after changing local basis |
| Scalar direction | Delete identity Pauli coefficient | Set the first diagonal entry to zero, use the projected Frobenius metric |
| Channel coefficients | Truncated powers of visibility, common scale 2⁴⁰ | Exact rational endpoint data, initial rounding on a 2⁻⁴⁸ grid |
| Gram factors | Integer square roots and divisions | Double precision proposal rounded to a 2⁻³⁹ lattice |
| Acceptance | Exact Gaussian integer residual | Exact Gaussian integer residual |
| Leaf tetrahedra | 46,051 at depth at most 14 | 46,051 at depth at most 14 |
| Transcript | [106,982 checks with caching](evidence/cover.txt) | [231,155 checks without caching](evidence/matrix-units.txt) |

The two runs agree in all twelve bands. They share the mathematical reduction and the grids. Their coefficients and residual calculations use different bases, arithmetic and implementations. A subdivision count is a diagnostic. Acceptance requires every terminal coefficient to pass. The primary program checks the shifted Gram residual in units of 2⁻⁶⁴. The second implementation checks both components against 2⁻³³. The largest observed component was 687694113162 divided by 2⁷⁸. Proposed factors may differ across platforms. Equations (19)–(21) and §4.2 account for entry rounding, transfer across the noise interval and the change of basis.

## Further checks and limitations

* [The tests](tests/test_cover.py) exercise the real decomposition, both signed lifts for all sixteen sign choices, the equality axis, precision bounds, malformed streams and altered transcripts. The [matrix exporter](tests/matrices.cpp) compares all 1,800 initial polarization matrices after removing the scalar direction. This floating-point comparison is a regression test.
* [A Kraus calculation](audit/alternative/direct.py) compares 120 deterministic trials with the matrix-unit construction. The maximum absolute discrepancy observed was below 10⁻¹⁵. Reversing the sign of the X contribution gave discrepancies above 10⁻⁵ in all 120 trials. Neither sample count supplies the coverage proof.
* The primary integer program also reproduced the stored transcript under Clang with undefined-behavior checks enabled. A clean-context AI-assisted audit reconstructed the matrix-unit calculation, reviewed the phases, transfer of error estimates and equality argument, and repeated the previous calculations. The audit is a technical cross-check. It provides no external peer review.
* [Cover.lean](formal/Cover.lean) contains 22 declarations for the scalar parts of the proof. [Two](evidence/cover-axioms.txt) require no axioms and twenty use only the standard axioms of propositional extensionality, classical choice and quotient soundness. The lemma on perturbations assumes entry bounds. The state reduction, construction and verification of the full family of matrices, and the coding and fidelity arguments are outside Lean. The [driver](audit/lean.py) checks all 60 declarations across the repository with Lean 4.36.0.
* Proposition 4 uses the equality classification and the binary discriminant characterization of the hyperdeterminant in [Ottaviani, Proposition 5.2(i)](https://arxiv.org/pdf/1301.0472#page=12). The strict fidelity bound applies to an ordinary deterministic encoder and decoder for one logical qubit. It gives no explicit separation from the bound and no converse for arbitrary block lengths.
