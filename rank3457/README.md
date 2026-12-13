# A divisibility condition on the Jacobian of a rational Diophantine sextuple

**Mikita Aharodni · 13 December 2026 · Research note for technical review**

Can [S3457](../unbounded/S3457.csv) be extended to a rational Diophantine septuple? **This case remains open.** Any seventh entry gives a rational point $Q$ on the curve below. For a suitable choice of sign its divisor class satisfies

$$
[Q-P_0]\in 4096 J(\mathbb Q),\qquad
C\colon y^2=\prod_{i=1}^{6}(1+a_i x),\qquad P_0=(0,1),\quad J=\operatorname{Jac}(C).
$$

This condition holds at every height. It is divisibility in the Jacobian. It does not impose divisibility of the numerator by 4096.

[Preprint](descent.pdf) · [LaTeX](descent.tex) · [По-русски](RESULT-RU.md) · [Audit](AUDIT.md) · [Audit](AUDIT.md) · [Run record](logs/summary.log) · [Lean 4](formal/Masks.lean) · [Checksums](SHA256SUMS)

## Proof and limitations

| Result | Where to check it |
|---|---|
| Theorem 1. Two primes restrict the first half of the divisor. Three more lift the divisibility from 4 to 4096. | [Proof and tables](divisors/POWERS.md), [point counts](divisors/powers.py), [Sage cross-check](crosscheck.py) |
| Theorem 3. Both residual classes lift to the four-Selmer group. Its order is 1024. The rank over the rationals is still between 1 and 3. | [Affine systems](affine.py), [first lift](certificates/e1.json), [second lift](certificates/e2.json), [inconsistent control](logs/control.log) |
| Theorem 4. No isogeny over the rationals reduces the normalized bound in equation (10) at the same level. | [Eight-prime test](compact.py), [Lean axiom report](logs/lean.log) |
| Theorem 5. Outside the known subspace every primitive quadratic support has coefficient height above $10^{39}$. Nine supports survive the square-class constraints in the box. All fail to lift. | [Enumeration proof](divisors/DIVISORS.md), [source](divisors/divisors.py), [record](logs/divisors39.log) |
| Proposition 6. The 26 quadratic fields give independent points over their compositum. Seven quadratic twists have rank exactly one. | [Examples](divisors/examples.json), [twist bounds](twists.csv), [local witnesses](certificates/twist-data.json), [independent elimination](check_binary.py) |

The two remaining Selmer classes could be represented by rational divisor classes or could give an obstruction to doing so. The value in equation (13) would distinguish one decisive case. [Two quadratic fields and eight norm identities](quadratic/quadratic-descent.md) give inputs to such a calculation. **The pairing in (13) has not been evaluated.** The extra points over quadratic fields do not furnish independent points over the rationals.

## Reproduction from a clone

Run the following commands at the repository root or at the root of the extracted archive, with the two directories side by side. The [preceding paper](../unbounded/extensions.pdf) supplies the elliptic sieve, the two-Selmer basis and the geometric conventions. The first command checks those computations for the full list and the second rechecks the necessary S3457 data before testing the new results.

```sh
sh unbounded/verify.sh
sh rank3457/verify.sh
```

The reference environment is SageMath 10.10, PARI/GP 2.17.4 and Lean 4.36.0 with Std. Use an activated SageMath environment or set `SAGE_PYTHON` to its Python executable. Set `LEAN` to the Lean executable if needed. The scripts accept an output directory as their first argument. Keep assertions enabled. The commands require no downloads.

For a short replay with ordinary Python 3.11 or later, assuming the two-Selmer basis, run

```sh
python3 unbounded/elliptic/verify.py
python3 rank3457/inputs.py
python3 rank3457/divisors/powers.py
python3 rank3457/divisors/divisors.py 38
python3 rank3457/check_binary.py
```

The short replay stops at $10^{38}$. Use 39 for Theorem 5. The [separate search on Kummer quartics](cover-search/) has its own instructions and uses basis-dependent heights. It is supplementary to the proof.

## Regenerating the models

The verifiers work from saved witnesses. To regenerate the second residual covering and twist models with SageMath, use a fresh output directory and the generator from the preceding paper.

```sh
work=$(mktemp -d)
export PYTHONPATH="$PWD/unbounded/genus2:$PWD/unbounded/genus2/generator"
base=unbounded/genus2/certificates/fast_cert.json
sage -python rank3457/generate2.py "$base" "$work/second.json"
sage -python rank3457/twists.py "$base" rank3457/divisors/examples.json "$work/twist-data.json"
```

The [generator](../unbounded/genus2/generator/) incorporates the [rStation software contribution](https://rstation.ai/r/diophantine_septuple/posts/225) and its [licence and attribution](../unbounded/genus2/generator/vendor/THIRD_PARTY.md). The [audit](AUDIT.md) separates shared inputs from independent arithmetic. The five Lean statements check the displayed finite linear algebra and order factorizations. The geometry and the full descents are not formalized. AI assisted with research, code, tests and writing. There has been no external peer review.
