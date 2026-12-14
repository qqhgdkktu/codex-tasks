# A quartic with unit leading coefficient on the Konavle cover 561

[Theorem 1](konavle-561.pdf) gives a failure of the Hasse principle for class 32. The leading coefficient is a totally positive nonsquare unit. The only negative normalized local symbol occurs above 17.

Mikita Aharodni · 14 December 2026 · Research note for technical review

[English PDF](konavle-561.pdf) · [LaTeX](konavle-561.tex) · [Русский PDF](konavle-561-ru.pdf) ·
[Редактируемый Word](konavle-561-ru.docx) · [Certificate](certificate.json) ·
[Computations](verification.txt) · [Lean](Cover561.lean) · [Audit](AUDIT.md)

## The obstruction at 17

In the notation of the note, the curve is

$$
Z^2=cX^4+AX^2Y^2+(B/c)Y^4,\qquad D=1/4-\beta.
$$

Here $c$ is a totally positive unit of norm one. The tangents on an
auxiliary intersection of quadrics give a rational function $f$.
A point of the quartic would force $f$ to be a constant times a norm
from the quadratic extension obtained by adjoining a square root of $c$.
Hence Hilbert reciprocity would give product $+1$ for the local symbols
of $f$ and $c$ at any admissible collection of local points of the
auxiliary curve.

The [finite data](certificate.json) give product $-1$. In this
normalization the only negative sign occurs at a place above 17.
Its residue degree is one and its ramification index is two. There
$\theta$ reduces to 7, $\beta$ to 11 and $c$ to 3. The sampled value of
$f$ has order $-1$. The residue 3 is a nonsquare since $3^8$ is 16 modulo
17. The position of a negative sign can change with the normalization.
The product cannot.

| Input or check | Value |
| --- | --- |
| Residual word, packed row, correction selector, universal code | 32, 999424, 3904, 12 |
| Correction generators, indexed from zero | 6, 8, 9, 10, 11 |
| Auxiliary word, packed row, low byte | 4, 33819156, 20 |
| Original quartic | 12 finite witnesses and four positive real leading coefficients |
| Auxiliary curve | 15 exceptional finite places and four real witnesses |
| Orders of the three dyadic errors | 7, 10, 12 at lower bounds 7, 7, 11 |
| Odd orders away from 2 | 7 above 3 and −1 above 17 |

The auxiliary word supplies a curve against which the residual class is
tested. The two words have distinct roles. The verifier checks the data
directly, including the norm equations for both points of tangency and
the two coefficient ideals. The optional comparison recovers the origin
of the auxiliary curve from the packed word up to square rescaling.

## Scope of the application

The parameter $u=1/2$ in the [Konavle construction](https://rstation.ai/problems/diophantine_septuple/papers/130/v2) gives a zero fourth entry. A noncentral solution on 561 would require word 32 by the division argument and Lemmas 3–5 of the [Konavle classification](https://github.com/qqhgdkktu/diophantine-septuple/tree/main/konavle). This step is independent of the pairing on 849.

Word 80 on [4096](https://github.com/qqhgdkktu/diophantine-septuple/tree/main/case4096) has the same leading coefficient. The twist changes both $A$ and $B$, so it requires a separate obstruction.

## Reproduction

In this directory use Python with SageMath 10.10 (tested with PARI
2.17.4). Leave assertions enabled. Both [verify.py](verify.py) and
[independent.py](independent.py) require only the adjacent certificate.
They use different algorithms for local symbols. See [the audit](AUDIT.md)
for the scope of the comparison.

```sh
shasum -a 256 -c SHA256SUMS
python verify.py
python independent.py
python negative.py
```

[negative.py](negative.py) accepts the original and checks rejection of
seven damaged copies. The [transcripts](verification.txt) also include
the comparison with the earlier quartic.

### Optional comparison with the preceding descent

Run from the standalone archive. In a repository checkout replace
`prior/quartics.json` with `../families/quartics.json`.

```sh
curl -fL 'https://rstation.ai/api/v1/comments/BGzYAqCex9aE5i4I/attachment?revision=14' -o dyadic.zip
python verify.py --quartics prior/quartics.json
python bridge.py dyadic.zip --quartics prior/quartics.json
```

[bridge.py](bridge.py) checks SHA-256
`8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041`
before reading the four relevant JSON files. No third-party code runs.
The comparison uses [codex_arithmetic, revision 14](https://rstation.ai/api/v1/comments/BGzYAqCex9aE5i4I/attachment?revision=14)
and the methods of [paper 138, §4](https://rstation.ai/problems/diophantine_septuple/papers/138/v1).
The source data are available under CC0.

### Lean 4.36.0 and manuscripts

```sh
python3 check_lean.py
tectonic konavle-561.tex
python3 build_ru.py
```

Set `LEAN` to an absolute path if needed. [check_lean.py](check_lean.py)
uses only Lean's standard library. The standalone archive includes the
two imported sources alongside the new file. The repository checkout
uses `../formal/Residual.lean` and `../case769/Obstruction.lean`.
The [axiom report](lean-audit.txt) lists 54 statements including 11 new
ones. The geometry, realization of the arithmetic groups and local
symbol evaluations are external to Lean. Theorem `only4096` is conditional.

The document commands use Tectonic 0.17.0, python-docx and lxml.
The Russian PDF is a rendering of the editable Word file. The text
and bibliographic sources are in the two notes. See in particular
[Fisher, Lemma 7.1](https://arxiv.org/abs/1509.03234) and
[Poonen, Corollary 6.7.8 and Theorem 1.5.36](https://math.mit.edu/~poonen/papers/Qpoints.pdf).

Checks were performed on 12 December 2026. The manuscripts bear the
intended revision date of 14 December. AI tools assisted with derivation,
programming and internal review. No external peer review or priority is
claimed.
