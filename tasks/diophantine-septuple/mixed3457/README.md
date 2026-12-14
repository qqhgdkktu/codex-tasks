# An eight-descent on the genus-two Jacobian of S3457

**Does the mixed Cassels–Tate pairing force rank one?** It vanishes. The calculation gives an eight-Selmer group of order 8192. The rank remains between one and three. The extension of S3457 and the [general rational Diophantine septuple problem](../) remain open.

Mikita Aharodni, 14 December 2026. Working paper for technical review.

[English paper](mixed.pdf) · [LaTeX](mixed.tex) · [Audit](AUDIT.md) · [Lean 4](Mixed.lean) · [Run record](logs/full.txt) · [Reproduction archive](Mixed-reproduction.zip?raw=1) · [По-русски](RESULT-RU.md) · [Word](Mixed-RU.docx?raw=1)

## Statement

For the [six fractions of S3457](../unbounded/S3457.csv), a seventh entry would be a nonzero rational $x$ distinct from all six such that every $1+ax$ is a rational square. Signs are unrestricted and zero is a square. See [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9).

Let $J$ be the Jacobian of $y^2=\prod_{a\in T}(1+ax)$ for this sextuple $T$. Let $e_1,e_2$ be the images in the Tate–Shafarevich group of the residual classes in the [four-descent](../rank3457/descent.pdf). For any half $a$ of $e_2$ in that group the result is

$$
\langle a,e_1\rangle_{\rm CT}=0,\qquad
\operatorname{Sel}_8(J/\mathbb Q)\simeq(\mathbb Z/8)^3\oplus(\mathbb Z/2)^4.
$$

The map from level eight to level four is surjective. A Selmer lift alone does not produce a rational divisor. No finiteness assumption on the Tate–Shafarevich group is used.

The [previous paper](../torsion3457/orbits.pdf) gives 48 or 49 independent 83-adic logarithmic directions on the genus-49 Jacobian. An extension requires 49. Proving rank one on $J$ would force 48. A further possible test is the pairing of a class $b$ satisfying $4b=e_2$ with $e_1$. Section 10 explains why that value is well defined. It has not been computed here.

## Reproduction

In a checkout of the research branch, run these commands inside this directory. The interpreter must import SageMath 10.10, with PARI 2.17.4 and Lean 4.36.0 available. Set `SAGE_PYTHON` and `LEAN` to absolute executable paths if needed. No network access is required.

~~~sh
shasum -a 256 -c SHA256SUMS
sh verify.sh
~~~

The [archive](Mixed-reproduction.zip?raw=1) contains the same driver, its inputs from the adjacent directories and a separate checksum manifest. After extraction, enter the extracted root, check `shasum -a 256 -c INPUTS.sha256` and run `sh mixed3457/verify.sh`. To check the earlier descent itself, use [its full driver](../rank3457/verify.sh) in the repository. See the [audit](AUDIT.md) for the distinction between these checks.

## Related calculation

[A bound for the forcing primes](FORCING.md) gives a separate refinement of [Cinna Davis’s family calculation](https://github.com/1337isnot1337/solved-conjectures/tree/c66ed1ca156a43e4305d33e5a704882df877987e/research/diophantine-septuple-forcing-primes). It treats the prime 7, bounds a forcing prime by 9643 for any six rationals, and checks all 4,485 original rows. This particular local test gives no additional primes for S3457.

AI tools assisted with the mathematical argument, code, writing and a separate audit. Lean covers six subsidiary statements. The geometric argument and the computation of the pairing require the written proof and SageMath. There has been no external peer review.
