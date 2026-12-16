# Octic norm classes for the rational Diophantine sextuple S3457

**Mikita Aharodni** · 16 December 2026 · Research note for technical review

**This descent concerns the rank of the six-factor Jacobian.** A subsequent [quadratic height argument](../quadratic3457/README.md) tackles the extension problem independently. We construct 156 explicit octic representatives for a higher descent and prove a restriction on the next 104 equations. The calculation does not determine the next Cassels–Tate pairing. The Mordell–Weil rank of the genus-two Jacobian remains between one and three.

[Preprint](ideals.pdf) · [LaTeX](ideals.tex) · [План по-русски](PLAN-RU.md) · [Run the checks](verify.sh) · [Lean](Masks.lean) · [Earlier fields and hypotheses](https://github.com/qqhgdkktu/mathematical-proofs/blob/7454373e17b3d401d1dff703380e11225e75d04a/tasks/diophantine-septuple/upper3457/fields.pdf)

## The question and the reduction

For the [six fractions in S3457](../unbounded/S3457.csv), find or exclude a rational number $x$ distinct from zero and all six entries, such that $1+ax$ is a rational square for every entry $a$. Both signs are allowed and a square can be zero. A solution would answer [Dujella’s Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9) and the [FrontierMath rational Diophantine septuple problem](https://epoch.ai/frontiermath/open-problems/diophantine-septuple) affirmatively. An exclusion would concern this sextuple only.

The [previous calculation](https://github.com/qqhgdkktu/mathematical-proofs/tree/7454373e17b3d401d1dff703380e11225e75d04a/tasks/diophantine-septuple) gives four target classes $\beta_j$ and thirteen fields $F_i$ of degree 512. The 52 elements $u_{ij}$ in quartic subfields $R_i$ have the required products of rational norms modulo squares. For each of three octic subfields $M_{ih}=R_i(\sqrt{a_h})$, the certificates give

$$
N_{M_{ih}/R_i}(V_{ijh})=u_{ij},\qquad
W_{ijh}=t_{ijh}V_{ijh},\qquad t_{ijh}\in R_i^\times .
$$

* Every initial $V_{ijh}$ fails a local norm test from $F_i$, even after arbitrary scaling by the quadratic base $K_i$. At 2767 the first example has opposite valuation parities on two forbidden branches.
* All 156 corrected $W_{ijh}$ pass the local norm tests. Under the earlier geometric and descent hypotheses, Theorem 2 gives the global norm classes. It applies to each labelled upper field separately and to all sixteen coordinate subfields between $K_i$ and $E_i$. The proof uses [Poitou–Tate duality](https://www.jmilne.org/math/Books/ADTnot.pdf#page=65), the transport identities and a character extension argument.
* Theorem 3 reduces the next construction to 104 products of quadratic norms over $R_i$. The right sides are explicit. A [companion calculation](../lift00/README.md) solves the two equations for the first pair and tests the resulting degree-32 elements. For each of the 52 pairs of equations, the four factor values in any solution must be independent in $R_i^\times/(K_i^\times R_i^{\times 2})$. Theorem 4 proves this for these right sides. This does not imply independence of rational points on the Jacobian.

The remaining steps are to produce compatible representatives higher in the tower and evaluate the global pairing on the selected cover. The [research plan](PLAN-RU.md) describes the tests at each step.

## Certificates and conventions

All indices start at zero. The order of $i$ is the order in [selection.json](../upper3457/selection.json). Read $j=0,1,2,3$ and $h=0,2,3$. A pair $[x,y]$ in $K_i$ means $x+y\sqrt{d_l}$. A pair of these pairs in $R_i$ uses $1,\sqrt{a_1}$. A four-tuple in $M_{ih}$ uses $1,\sqrt{a_1},\sqrt{a_h},\sqrt{a_1}\sqrt{a_h}$ over $K_i$.

| Input | Meaning | Check |
| --- | --- | --- |
| [Quadratic and quartic factors](factors.json) | Row $4i+j$ contains $[n,X,Y,z,q]$, four conics, the quartic scale and auxiliary primes | [Exact norm products](verify.log) |
| [Splitting branches](branches.json) | Field index, prime, base root, four middle roots | [Local and ideal verifier](verify.py) |
| [Initial octics](octic.json) | Three elements per row $4i+j$, with exact norms | [Standard-library replay](octic.py) |
| [Obstructions](obstructions.json) | One prime and root tuple per initial octic. The checker recovers the forbidden slots | [Local orders](obstruction.log) |
| [Corrections](corrected.json) | Key `i-j-h` gives the two coefficients of $t_{ijh}$ and the new auxiliary places | [All-place replay](corrected.log) |
| [Single factors](both.json) | Two primes with opposite parities for each equation | [208 exclusions](both.log) |
| [Joint restrictions](independence.json) | Three valuation rows and a final nonsquare witness for each pair | [Second calculation in Sage](recheck.py) |

In each correction record, an additional place is `[p,r,roots]` with $r^2=d_l$ modulo $p$. Each root is a coefficient and an exponent in the quadratic residue field with generator $s$, $s^2=a_h$. The checks count places with multiplicity across records. The 19,872 checks on the original support and at infinity are supplemented by an ideal calculation outside the marked places. The numerical count alone would not justify an assertion over all primes.

## Reproduction

The quick checks require Python 3.11 or later with the standard library. The other modes use the Python interpreter distributed with SageMath 10.10. The arithmetic mode also uses Lean 4.36.0. Keep the sibling input folders in place. In this directory run

```sh
sh verify.sh quick
export SAGE_PYTHON=/path/to/sage/bin/python3
export LEAN=/path/to/lean
sh verify.sh arithmetic
sh verify.sh octic
sh verify.sh higher
sh verify.sh transport
```

The variables may be omitted when `python3` already imports Sage and `lean` is the pinned version. The command `sh verify.sh full` runs the five modes. To check hashes run `shasum -a 256 -c SHA256SUMS`. To export the 104 right sides in a directory with no existing `next-targets.json`, run `"$SAGE_PYTHON" /path/to/ideals3457/next_step.py --export`. The digest in [targets.log](targets.log) refers to compact JSON with sorted keys.

The verifier uses the coefficients and geometric identifications of the preceding descent as inputs. It does not rederive the geometry or repeat the lattice search. The transport mode recomputes 2,112 identities. The higher mode repeats the local arithmetic with 83 additional precision units. [Five negative controls](controls.log) test altered inputs. A separate search-code correction at odd ramified primes accounts for the valuation of the denominator. The old norm identities stand on their independent exact verifiers.

[Cups.lean](Cups.lean) checks thirteen binary spans, and [Masks.lean](Masks.lean) checks the finite orthogonality calculation for all 52 rows. The [first](lean.log) and [second](masks.log) axiom reports list only `propext`. Local symbols, the input matrices, the number-theoretic argument and the pairing have not been formalized in Lean here.

## Related calculations

The preprints [rStation 222, v2](https://rstation.ai/problems/diophantine_septuple/papers/222) and [224, v1](https://rstation.ai/problems/diophantine_septuple/papers/224) report 29 exclusions. The [comparison](comparison.log) checks all 435 pair products, identifies eight matches with the [local census](../unbounded/results.csv) and separates every one of the 29 Jacobians from S3457 by an absolute Frobenius trace. This rules out direct transfer by rational isogeny, even up to quadratic twist. It does not certify their rank computations. The [nonregular surface](https://rstation.ai/problems/diophantine_septuple/papers/223) concerns a different locus. See also [Fisher and Yan](https://arxiv.org/abs/2306.06011) on the first pairing and [Biasse, Fieker, Hofmann and Page](https://arxiv.org/abs/2002.12332) on norm relations.

AI tools assisted with mathematical analysis, implementation and exposition. The note has not undergone external peer review.

## По-русски

[Что уже доказано и как продолжить](PLAN-RU.md). Для S3457 построены 156 исправленных элементов в полях степени 8. Для следующей ступени известны 104 правые части. В каждой паре уравнений нужны четыре независимых класса множителей. Спаривание остаётся невычисленным. Вопрос о седьмом числе для S3457 разобран [отдельно](../quadratic3457/RESULT-RU.md).


## Optional reconstruction of the earlier witnesses

The current research branch includes the corrected search code. Apply the patch only when reconstructing the previous checkout.

The verification scripts above need no search code. The stand-alone release also contains a patch for the earlier search programs, relative to [7454373](https://github.com/qqhgdkktu/mathematical-proofs/commit/7454373e17b3d401d1dff703380e11225e75d04a). It corrects a ramified denominator unit and clears a possible half-integral Gram matrix. At the root of a clean copy of that revision, check the patch before applying it. The regression commands use SageMath.

```sh
git apply --check /path/to/search-fixes.patch
git apply /path/to/search-fixes.patch
cd tasks/diophantine-septuple/tower3457/search
python3 -B ramified_test.py
python3 -B run.py 47-0-2
```

The first command in the search folder checks 192 local square classes. The second reconstructs two witnesses from an earlier descent. These are separate from the 156 octic certificates.
