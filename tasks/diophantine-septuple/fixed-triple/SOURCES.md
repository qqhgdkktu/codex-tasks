# Which recent height theorems apply to S3457?

Mikita Aharodni, 15 December 2026. A source note accompanying [Rational Diophantine septuples through a fixed triple](triple.pdf).

The [OpenAI revision examined](https://github.com/openai/math/commit/d8a83e95f2784780115951f4e26343f0de305676) merges the [14 December manuscripts](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/history.md#december-14-2026). The [12 December group](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/history.md#december-12-2026) contains the two statements closest to this problem. The [repository introduction](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/README.md) attributes the collection to an unnamed internal model. The distinctions below concern the published statements and proof artifacts.

## A surface instead of a list of integers

[Theorem C(i) in the Vojta manuscript](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Vojtas-conjecture-and-strong-Bombieri-Lang-December-11-2026/paper.pdf) asserts finiteness off the geometric exceptional locus. Take the smooth projective double cover of [§2 of the present paper](triple.pdf#page=2) with empty boundary, over the rationals. The branch calculation proves general type even after resolving the two nodes in the case of an antipodal pair. A proper exceptional locus and finitely many remaining rational points suffice for non-density. Equivalently, one can take the empty-boundary, degree-one case of the truncated height inequality with an ample height off a proper exceptional set, using the canonical divisor when it is ample.

What remains after this substitution is a separate problem. A curve on the surface might still carry infinitely many pairs. Sections 3 and 4 identify every possible graph supporting such a family of varying entries and show that its pairs are regular. Section 5 excludes four mutually compatible additional entries outside finitely many exceptions. This reasoning cannot identify a particular member of the finite exceptional set.

The [family 383 formalization guide](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/383.md) gives the declared scope. [Andrew Sutherland's independent check](https://math.mit.edu/~drew/vojta/) concerns [revision 0a7d702ba75d](https://github.com/openai/math/tree/0a7d702ba75db81ba09de7600adeefcd637588c1/lean). It records successful Lean kernel and lean4lean replays of 1,789 modules and a failed comparator test involving auxiliary proofs. It leaves the match between the formal statements and the mathematical claims for separate review. No external build was rerun for this note. Theorem 1 specifies the required geometric hypothesis explicitly.

## The exact numerical gap

[Theorem B of the abc manuscript](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L174-L197) estimates a truncated count for squarefree binary forms. With the six entries written as $A_i/B_i$, take

$$
F(U,V)=V\prod_{i=1}^{6}(A_iU+B_iV).
$$

For a primitive pair $(N,d)$ the count is the logarithm of the radical of $F(N,d)$. The form is primitive. The square conditions bound this count by $3.5h+144$, where $h=\log\max(|N|,d)$. Degree seven with error parameter one half would give $4.5h$ on the left. The question is whether the error is small enough to contradict the lower bound. [Equation (14)](triple.pdf#page=7) shows that a constant at most $4.20\cdot10^{10444}$ suffices. The [qualification about effective error terms](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L364-L372) applies to Theorem B. The explicit estimate for three integers in Theorem A does not by itself provide that seven-factor constant.

## The December 14 spectral method

The [latest group](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/history.md#december-14-2026) develops arithmetic tensor geometry, including manuscripts on [Beal's conjecture](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf) and on [powerful progressions](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026/paper.pdf). For our problem, the relevant feature is the comparison of local contacts with several targets on the projective line. In the [absolute spectral height inequality](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L844-L865) the left side subtracts the weighted height of each flag and the input data must satisfy a stability condition. Using the full contact gain with all seven original targets while discarding these costs would overstate the bound. The [unrestricted-weights clause](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026/build/main.tex#L1580-L1598) assumes nonrational marks. The proposed extension $N/d$ is rational. No contradiction for S3457 was obtained from this specialization.

The [formalization guide for family 385](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/lean/docs/385.md) distinguishes the Lean proof of Beal's conjecture from the written proof and identifies three manuscripts whose principal results are outside that formalization. No transfer from the Beal proof to the general spectral inequality is assumed here.

## Descent

[Fisher and Yan](https://arxiv.org/abs/2306.06011) compute the Cassels–Tate pairing on the two-Selmer group of a genus-two Jacobian. Our [earlier eight-descent](../mixed3457/mixed.pdf) and [current calculation](../sixteen3457/NOTES.md) concern successive lifts. A nonzero value of the next pairing would imply rank one. Neither finiteness of exceptions nor a large height lower bound computes that value.
