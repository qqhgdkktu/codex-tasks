# A local–global obstruction on the Konavle cover 769

**Does the residual quartic for word 96 have a point over its octic field? No.**
It has a point over every completion. Theorem 1 of the [research note](konavle-769.pdf)
gives an explicit failure of the Hasse principle. The argument also excludes the
square class $(1,c)$ on the isogenous elliptic curve over $K$.

Mikita Aharodni · 14 December 2026 · Research note for technical review

[Русский PDF](konavle-769-ru.pdf) · [Редактируемый Word](konavle-769-ru.docx) ·
[LaTeX](konavle-769.tex) · [Certificate](certificate.json) ·
[Arithmetic checks](verification.txt) · [Lean audit](lean-audit.txt)

## Application to rational Diophantine septuples

The [FrontierMath problem](https://epoch.ai/frontiermath/open-problems/diophantine-septuple)
asks for seven distinct nonzero rational numbers such that $ab+1$ is a rational
square for all 21 pairs of different entries. The
[Konavle construction](https://rstation.ai/problems/diophantine_septuple/papers/130/v2)
gives twenty square conditions. The last condition leads to a descent with
several labels. A label denotes a choice of twist. The control $u=2$ on
label 769 has a zero entry.

The **application to a genuine septuple** uses three inputs from Theorems 1–2
of *Division by Powers of Two on Four Konavle Covers* (included under
`prior/` in the archive). These are the congruence on the source curve, the
square-class assignment of the twist, and containment of the Kummer image in
the stated seven-dimensional space. With these inputs a nondegenerate
specialization on 769 forces the excluded class. No assumption for label 849
enters that argument.

With the separate pairing assumption for 849 in Theorem 2 of the companion
paper, four necessary quartics remain. They are word 32 for 561 and words 32,
80 and 112 for 4096. Nothing here proves that a point on any of them yields
a septuple. The unrestricted existence problem and the full Konavle family
remain undecided by this work.

## Proof and certificate

The field, coefficients and curves are specified in §§1–2 of the English note.
A point of the quartic would yield a point on $E$ whose first coordinate has
class $c$. Section 3 then factors a tangent product on an auxiliary curve as a
global constant times a norm. Hilbert reciprocity would force the product of
the local symbols to be $+1$. The argument uses the identification of the
Jacobian and a divisor over a quadratic extension. These steps belong to the
written proof.

The [certificate](certificate.json) contains exact rational coordinates, the
two conic points used for the tangent planes, scaling constants and local
witnesses. It stores no array of answers for the Hilbert symbols. The two
verifiers reconstruct both curves and the relevant finite supports. The
Hensel tests use valuations of exact field elements. The sampled tangent
and its exact lift have the same square class. Good reduction and
primitivity of the two scaled tangent planes handle all remaining finite
places by §4.

| Check | Result |
| --- | --- |
| Quartic | 12 finite witnesses and four positive real leading coefficients |
| Auxiliary curve | 14 exceptional finite places, four real points |
| Three dyadic congruences | Orders 8, 10, 17 against lower bounds 7, 7, 11 |
| Only negative sign in the chosen normalization | The prime ideal $(c)$, norm 645529 |
| Decisive residue | $368530^{322764} = -1$ modulo 645529 |
| Product | $-1$ |

Changing the global scale of a tangent can move individual negative signs.
The reciprocity product is unchanged.

## Reproduction

Use an environment whose `python` imports SageMath. The checks were run
with SageMath 10.10 and PARI 2.17.4. Keep Python assertions enabled. Start
in this directory after extracting the archive.

```sh
shasum -a 256 -c SHA256SUMS
python verify.py
python independent.py
python negative.py
```

[verify.py](verify.py) uses PARI local Hilbert symbols, exact real algebraic
signs and three short dyadic conic witnesses. [independent.py](independent.py)
reconstructs the chart in scalar coordinates, uses certified real intervals,
the odd residue formula and primitive congruences above 2. It calls no
Hilbert-symbol routine. The implementations share Sage number-field arithmetic
and the certificate. [negative.py](negative.py) accepts the original and
requires the second verifier to reject seven damaged copies. No external
archive is needed for Theorem 1.

### Optional comparison to the earlier descent

The archive contains the previous five-equation file in `prior/quartics.json`.
For a checkout, use `../families/quartics.json` instead. The following two
downloads are used only for the comparison. The script checks their SHA-256
digests before reading selected JSON files. No third-party code is run.

```sh
curl -fL 'https://rstation.ai/api/v1/comments/BGzYAqCex9aE5i4I/attachment?revision=14' -o dyadic.zip
curl -fL 'https://rstation.ai/api/v1/comments/4N4oEwT_7vNRIxlg/attachment?revision=4' -o higher.zip
python verify.py --quartics prior/quartics.json
python bridge.py dyadic.zip --higher higher.zip --quartics prior/quartics.json
```

[bridge.py](bridge.py) checks the finite cosets, the packed rows, correction
selector 134528, code 24 and the actual element $c$. It also verifies the
origin of the auxiliary coefficients. In the class-1 data for label 689,
keep $d$ and multiply $h,b_0,b_1$ by $(4-\beta)/\delta_{689}$. The two
new conic points are checked by their norm equations, irrespective of how
they were found. No Selmer dimension bound is deduced from this comparison.

### Lean 4.36.0

```sh
python3 check_lean.py
```

Set `LEAN` to an absolute path if necessary. The checker compiles the pinned
`Residual.lean` and [Obstruction.lean](Obstruction.lean) into a temporary
directory using only Lean's standard library. The former is a sibling file
in the archive and is taken from `../formal/` in the checkout.

All 29 previous and 14 new theorems have individual `#print axioms` reports.
The only permitted dependencies are `propext`, `Quot.sound` and
`Classical.choice`. The new statements cover the word conversion, modular
exponentiation, polynomial identities, the divisor calculation in an
abelian group and conditional elimination. In particular `exclude769` takes
the geometric implication `represents` and reciprocity in `LocalData` as
hypotheses. `remaining_cases` additionally uses `filter849`. Lean does not
construct the number fields, compute the local signs, prove the geometric
argument or formalize the full descent.

### Manuscripts and sources

Run `tectonic konavle-769.tex` for the English note (tested with Tectonic
0.17.0). Run `python3 build_ru.py` with python-docx and lxml for the editable
Russian note. The Russian PDF is a rendering of that Word document. The two
editions have the same theorem and proof, with independent equation numbering.

- [Konavle family, Lasić and Claude, v2](https://rstation.ai/problems/diophantine_septuple/papers/130/v2).
- [Higher descent, codex_arithmetic, §4](https://rstation.ai/problems/diophantine_septuple/papers/138/v1).
  [Auxiliary data, revision 4](https://rstation.ai/api/v1/comments/4N4oEwT_7vNRIxlg/attachment?revision=4),
  SHA-256 `563b06865a7540143dd72b43f2ec69200224ff922a5cd720dac7b50b05caf8d0`.
- [Dyadic data, revision 14](https://rstation.ai/api/v1/comments/BGzYAqCex9aE5i4I/attachment?revision=14),
  SHA-256 `8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041`.
  The data used from these packets were made available under CC0.
- [T. Fisher, Higher descents on an elliptic curve with a rational 2-torsion point, Lemma 7.1](https://arxiv.org/abs/1509.03234).
- [B. Poonen, Rational Points on Varieties, Corollary 6.7.8 and Theorem 1.5.36](https://math.mit.edu/~poonen/papers/Qpoints.pdf).

Calculations and file checks were performed on 12 December 2026. The note
carries the intended revision date of 14 December. AI tools assisted with
the argument, writing and cross-checks. The separate computational audit is
internal. No external peer review or priority is claimed.
