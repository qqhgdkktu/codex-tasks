# Three failures of the Hasse principle on the Konavle cover 4096

**Do the three residual quartics have points over the octic field? No.**
All three have points over every completion. Theorem 1 of the
[research note](konavle-4096.pdf) excludes global points without
a height restriction or any assumption about the earlier Selmer bounds.
Theorem 2 applies the result to the Konavle family under explicit
descent hypotheses. The unrestricted rational Diophantine septuple
problem remains open.

Mikita Aharodni · 14 December 2026 · Research note for technical review

[English PDF](konavle-4096.pdf) · [LaTeX](konavle-4096.tex) · [Русский PDF](konavle-4096-ru.pdf) ·
[Редактируемый Word](konavle-4096-ru.docx) · [Certificate](certificate.json) ·
[Calculations](verification.txt) · [Lean 4](Cover4096.lean) · [Audit](AUDIT.md)

## Two obstructions for three classes

For $D=1/25-\beta$ put $H=3(129\beta^2+48\beta+48)$,
$A=-48(\beta+2)D$ and $B=16HD^2$. The three curves have equations

$$
\mathcal D_i:\quad Z^2=c_iX^4+AX^2Y^2+(B/c_i)Y^4,\qquad i\in\{80,32,112\}.
$$

The field and all coefficients are specified on page 1. The labels are
binary coordinates in the earlier descent. Each row of the next table is
a product of Hilbert symbols on one auxiliary intersection of two quadrics.
By the divisor and norm argument of §§2–3, a global point on a target
would force **both signs in its column to be positive**.

| Auxiliary curve | Word 80 | Word 32 | Word 112 | Residue field at the negative signs |
| --- | ---: | ---: | ---: | ---: |
| A | −1 | −1 | +1 | 25 elements |
| B | −1 | +1 | −1 | 625 elements |

Every column contains a negative sign. In the chosen normalization the
only negative local symbols occur at two distinct places over 5. Their
residue norms down to the field of five elements are respectively
$3,2,1$ and $3,4,3$ in column order. The nonsquares are 2 and 3.
A different normalization can move individual negative signs. It leaves
the products unchanged.

The leading coefficient for word 80 also occurs on [cover 561](https://github.com/qqhgdkktu/diophantine-septuple/tree/1bfd51d57938021fb39cc9288a06eabff445ee2a/case561).
The twist here changes both $A$ and $B$. The local points and the tangent
products are specific to 4096. In particular, for words 32 and 112 the
leading coefficient has order one at a place above 645529. Section 5
checks square residues of the two tangent products at that place.

## Scope of the conclusions

* **Three curves.** The proof and [finite data](certificate.json) give
  unconditional failures of the Hasse principle for these explicit curves.
  They exclude the corresponding three Kummer classes on the isogenous
  curve as well.
* **Rank.** The three nonzero classes form the nonzero part of a plane.
  If the global Kummer image lies in the indicated seven-dimensional
  space, it has dimension at most five. With the rational two-torsion
  this gives rank at most four for the curve over the octic field.
* **Konavle.** The [four-cover reduction](https://github.com/qqhgdkktu/diophantine-septuple/blob/1bfd51d57938021fb39cc9288a06eabff445ee2a/report/konavle.pdf)
  uses a source congruence, a twist assignment and upper inclusions
  for the Kummer images. Under these assumptions the three quartics
  exhaust the alternatives on 4096. Together with the results for
  [561](https://github.com/qqhgdkktu/diophantine-septuple/tree/1bfd51d57938021fb39cc9288a06eabff445ee2a/case561) and
  [769](https://github.com/qqhgdkktu/diophantine-septuple/tree/1bfd51d57938021fb39cc9288a06eabff445ee2a/case769), only word 32
  on 849 remains before the separate pairing condition on 849. With
  that condition the entire Konavle family is excluded.
* **Rational Diophantine septuples.** The [Konavle construction](https://rstation.ai/problems/diophantine_septuple/papers/130/v2)
  satisfies 20 of the 21 pair conditions. An arbitrary seven-tuple
  need not belong to it. The [FrontierMath question](https://epoch.ai/frontiermath/open-problems/diophantine-septuple)
  is not settled by these results.

## Reproduction

Run in this directory with assertions enabled. Use Python with SageMath
10.10 (tested with PARI 2.17.4) for the first three programs. Only the
local files are needed for the proof of Theorem 1.

```sh
shasum -a 256 -c SHA256SUMS
python verify.py
python independent.py
python negative.py
python3 compare_tables.py
python3 check_lean.py
```

[verify.py](verify.py) reconstructs the matrices and checks the tangent
functions and local symbols. [independent.py](independent.py) computes
the signs from the odd-place formula and primitive solutions of conics
over dyadic residue rings. Both use SageMath number-field arithmetic.
[negative.py](negative.py) accepts the original data and rejects eleven
alterations. [compare_tables.py](compare_tables.py) compares the constants
in the SageMath and Lean sources. [check_lean.py](check_lean.py) requires
Lean 4.36.0 on PATH or an absolute path in the environment variable
`LEAN`. It rechecks 54 earlier statements and 38 new ones. See the
[axiom report](lean-audit.txt) for the complete list.

### Optional comparison with the earlier descent

The standalone archive includes the earlier quartic table and three
companion notes in `prior/`. In the repository checkout use
`../families/quartics.json` in place of `prior/quartics.json`.

```sh
curl -fL 'https://rstation.ai/api/v1/comments/BGzYAqCex9aE5i4I/attachment?revision=14' -o dyadic.zip
python verify.py --quartics prior/quartics.json
python bridge.py dyadic.zip --quartics prior/quartics.json
```

[bridge.py](bridge.py) checks the source digest before reading four
JSON files. It recovers the finite cosets, the three target coefficients
and the two auxiliary classes up to the exhibited changes of square class
representative. It executes no code from the external archive.
The prior data and the construction are described in [paper 138, §4](https://rstation.ai/problems/diophantine_septuple/papers/138/v1)
and [revision 14](https://rstation.ai/api/v1/comments/BGzYAqCex9aE5i4I/attachment?revision=14).

### Manuscripts

```sh
tectonic konavle-4096.tex
python3 build_ru.py
```

The document sources use Tectonic, python-docx and lxml. The Russian
PDF is a rendering of the editable Word document. Both texts contain
the argument, the key local data and the limitations. For background
see [Fisher, Lemma 7.1](https://arxiv.org/abs/1509.03234) and
[Poonen, Corollary 6.7.8 and Theorem 1.5.36](https://math.mit.edu/~poonen/papers/Qpoints.pdf).

Checks were performed on 12 December 2026. The manuscripts bear the
intended revision date of 14 December. AI tools assisted with derivation,
programming, writing and internal review. No external peer review or
priority is claimed.
