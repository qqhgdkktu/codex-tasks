# Five uses of the depolarizing channel and a sharp bound for one logical qubit

Mikita Aharodni · 16 December 2026 · Supplement to the [C11 preprints](../../README.md) for technical review

**The five-use quadratic threshold satisfies 0.221392221577… = q₃ = q₄ ≤ q₅ < 0.221570.** This improves the upper endpoint 0.221702 in [Theorem 1 of the five-use preprint](../../reports/five-use-en.pdf). The original PDF records the earlier bound. The new calculation removes 42.61% of the interval between q₃ and that endpoint. The exact value of q₅ and the unrestricted capacity threshold q∗ remain open.

## What the bound measures

Use the total probability q of a nonidentity Pauli error, with 0 ≤ q ≤ 3/4. Put t = 1 − 4q/3 and T(X) = tX + (1 − t) tr(X) I/2. Write Φ for n independent applications of T. The threshold qₙ is the supremum of q admitting a unit vector u and a complex operator W with

    f(u,W) = u† [Φ(W†W + WW†) − 2 Φ(W)†Φ(W)] u < 0.

A witness extends to one more site by tensoring W with the identity. Nonnegativity propagates to higher noise by factoring out the extra channel and applying the Schwarz inequality to W and W†. See [Goel, §§2–3](https://github.com/david44hello/paper_depolarizing-capacity-quadratic-criterion/blob/a2293a937630467c832501e0b6d46089a644467e/paper_S013_v1.04.tex#L240-L335) for the quadratic criterion and its proposed capacity implication. The bounds here concern the inequality itself.

## A certificate at 22157/100000

The [proof in §§1–3](../../paper/five-use.tex) applies with the [new rational data](methods/upper/expected.json) and [certificate](methods/upper/certificate.json). Shift W by a scalar to make it traceless, then normalize its Frobenius norm. At a global minimum μ of f on the two unit spheres, both eigenvalue equations hold. In the notation of the [derivation](methods/README.md), the two input corrections vanish and each operator correction equals μ times the squared norm of the corresponding Pauli weight component. The factor multiplying μ is positive because the projections are mutually orthogonal and all four coefficients exceed −1.

A search reweighted the Pauli sectors, then used near-zero eigenmodes to refine the six corrections and three auxiliary scales. The proposed certificate is checked in integer arithmetic. The first implementation tests the four matrices in 84 blocks split into 224 pieces of order at most 558. A floating-point proposal for each change of basis is rounded before the exact diagonal dominance test. The second implementation rebuilds the channel using Pauli conjugations and enumerates the subsets directly. The implementations share the spin basis and residual identity. All 175,590 integer residual coefficients must agree by digest. Strict positivity gives μ > 0. Compactness and continuity then move the bound a little to the left, explaining the strict upper inequality.

## Which inputs can improve the test?

* [Pure stabilizer states](syndromes/README.md) through eight uses cannot exceed the one-use threshold 3(1 − 1/√2)/4. W is unrestricted.
* [One encoded qubit](outer/README.md) allows every complex superposition in any two-dimensional stabilizer code and its local unitary images. For each n from 3 to 6 the supremum in this class is the same number b, strictly between 0.22003334355208244007710509646385997 and 0.22003334355208244007710509646385998. The test operator remains unrestricted. The [sharp block](outer/sharp/README.md) requires a transition out of the code. Restricting the second vector to the same code misses it.
* [Phases](methods/PHASES.md) matter even when all reduced input spectra agree. At q = 0.2165 changing the sign of a single amplitude changes whether a five-qubit input admits a violation. This rules out a decision based only on those spectra.
* [Six-coordinate supports](methods/sparse6words/NOTE.md) include 232,144 of the 906,192 possible supports covered at q₃, counting earlier reductions. This count measures sets of basis labels, not a fraction of all states. [Six-use checks](outer/six/eight.log) provide examples below q₃. They leave the unrestricted six-use question open.

## Reproduce the results

From this directory use CPython 3.12 and a C++17 compiler named `c++` supporting `__int128`. The checks use NumPy 2.3.5, SciPy 1.16.3 and python-flint 0.9.0. Keep Python assertions enabled. The detailed working notes are in Russian.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r methods/requirements.txt
python -B methods/replay.py hashes upper
python -B syndromes/replay.py
python -B outer/replay.py all
```

Look for `Matching residuals and full positivity PASS 22157/100000`, `ALL SYNDROME TESTS PASS` and `PASS requested mode all` with zero exit codes. The expected residual SHA-256 is `a794b6091e3b7da570cdc62b74bddb7280269377e7b1fb9428b2ddee4b7b978c`. Run `python -B methods/replay.py` without arguments for all seven groups, including the phase and support checks. Each directory includes its own file manifest. The numerical search is optional.

These are computer-assisted research claims for [Open Quantum Problems C11](https://openquantumproblems.com/p/C11). OpenAI Codex and parallel agents contributed substantially to the derivations, search, checks and writing. No external peer review or Lean formalization is claimed for this supplement. The [earlier checks](../../BLOCK-AUDIT.md) and partial formalizations have separate scopes.
