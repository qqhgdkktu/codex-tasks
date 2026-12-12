# Rational points on the Konavle curve of almost Diophantine septuples

**Mikita Aharodni** · 14 December 2026 · Research note for technical review

[English preprint](konavle-exclusion.pdf) · [LaTeX](konavle-exclusion.tex) · [Кратко по-русски](konavle-exclusion-ru.pdf) · [Word](konavle-exclusion-ru.docx?raw=1)

**Theorem 1.** The two square equations of [Lasić and Claude, paper 130 v2](https://rstation.ai/problems/diophantine_septuple/papers/130/v2) have exactly 32 rational affine solutions. None yields a rational Diophantine septuple. The proof is computer-assisted and has no height cutoff. The general existence question remains open.

[Proof dependencies](#companion-proofs) · [Related work](RELATED.md) · [Verification](review.md) · [Reproduction](#reproduction) · [Archived proof at c51e295](https://github.com/qqhgdkktu/diophantine-septuple/tree/c51e2951bc53ad42eadb353521374172e0fe5332/konavle)

## Classification

For $v=u^2$ put

$$
\begin{aligned}
 F(v)&=129v^2+48v+48,\\
 \Psi(v)&=2704v^8-8v^7+37057v^6+85798v^5+47617v^4\\
 &\quad+17200v^3-1184v^2-2816v+256.
\end{aligned}
$$

The rational solutions of $w^2=F(u^2)$ and $z^2=\Psi(u^2)$ consist of the following positive triples with all independent sign changes. The labels index square classes over the field of a root of $\Psi$.

| Label | Positive $u$ | Positive $w$ | Positive $z$ | Failure at positive signs |
|---:|---:|---:|---:|---|
| 561 | 1/2 | 33/4 | 81/16 | Fourth member zero |
| 769 | 2 | 48 | 20736 | Second member zero, last pair undefined |
| 849 | 1 | 15 | 432 | First member zero |
| 4096 | 1/5 | 177/25 | 4666248/390625 | Fifth and sixth members both 85/132 |

Every positive row gives eight signed triples. Negating the parameter negates the members, and changing the sign of the first square root interchanges two pairs. The last sign records the choice of a square root after denominators are cleared. At the pole the equations still make sense, although the construction does not. A zero square is allowed. A zero or repeated member is not.

## Companion proofs

Start with §§1–2 for the passage from the original formulas to the two equations. Lemmas 3–5 justify the hypotheses used in [local division](../report/konavle.pdf). The calculation in §7 retains all six possible quartics, including word 32 on 849. Only Theorem 1 of each earlier quartic note is used. The result is confined to this curve on the [larger surface](https://rstation.ai/problems/diophantine_septuple/papers/139).

| Step | Mathematical statement | Calculation |
|---|---|---|
| [Appendix A. Rational source](source/) | A saturated rational basis, eight coefficient classes, normalization at four centres and dyadic depth bounds | [SageMath](source/source_check.py), [sieve](../families/verify.py), [direct enumeration](../independent/grid.cpp) |
| [Appendix B. Square classes](twist/) | Support, a certified class-number bound and 13 independent characters determine the twist | [Verifier](twist/twist.py), [results](twist/verification.txt) |
| [Appendix C. Global Kummer images](kummer/) | 48 complete local images and exact norm lifts imply the four upper inclusions | [Primary](kummer/verify.py), [alternate](kummer/alternate.py), [results](kummer/alternate.txt) |
| [Local division](../report/konavle.pdf) | One global orientation, no mixed signs and six possible words before any pairing filter | [Odd reductions](../families/sage_odd.py), [dyadic arithmetic](../families/sage_dyadic.py), [other implementation](../families/local_lattice.py) |
| [All-place obstruction](konavle-exclusion.pdf#page=8) | Each of the six quartics has local points everywhere and no point over the octic field | The six cases in the table below |

| Label | Word | Scalar selector | Proof | Certificate |
|---:|---|---|---|---|
| 561 | 32 | 3904 | [Theorem 1 on 561](../case561/konavle-561.pdf) | [561 data](../case561/certificate.json) |
| 769 | 96 | 134528 | [Theorem 1 on 769](../case769/konavle-769.pdf) | [769 data](../case769/certificate.json) |
| 849 | 32 | 132224 | [Theorem 7 in the present paper](konavle-exclusion.pdf#page=9) | [849 data](certificate849.json) |
| 4096 | 32, 80, 112 | 132224, 3904, 134080 | [Theorem 1 on 4096](../case4096/konavle-4096.pdf) | [4096 data](../case4096/certificate.json) |

A global point would force the relevant products of local Hilbert symbols to equal $+1$. For each quartic at least one product equals $-1$. The word 32 occurs on three covers. Even the same scalar selector on 849 and 4096 gives different equations because the twist changes. The [earlier pairing calculation](https://rstation.ai/r/diophantine_septuple/posts/128#comment-BGzYAqCex9aE5i4I) already obstructs the class on 849. The direct calculation here removes the need to assume that pairing row.

## Reproduction

Use the repository root, an assertion-enabled Python interpreter with SageMath 10.10 and PARI 2.17.4, a C++17 compiler and Lean 4.36.0. In an installation using the Sage launcher, replace `python` with `sage -python` if that option is supported. Set `LEAN` to the executable if it is outside PATH.

```sh
mkdir -p build
curl -fL 'https://rstation.ai/api/v1/comments/BGzYAqCex9aE5i4I/attachment?revision=14' -o build/dyadic.zip
python konavle/reproduce.py build/dyadic.zip --alternate --lean
```

The [driver](reproduce.py) checks SHA-256 `8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041` before reading the external data. The programs read JSON from this revision of codex_arithmetic’s archive. No program from the archive runs. Omitting `--alternate` skips the second reconstruction of the Kummer upper spaces. Omitting `--lean` skips only the formal check. The [run log](verification.txt) covers 32 programs, including rejection of 35 deliberately corrupted certificates. The [audit](review.md) identifies the mathematical arguments outside the computations.

The 849 obstruction alone needs only SageMath and the files in this directory.

```sh
python konavle/verify849.py
python konavle/independent849.py
python konavle/negative849.py
```

For the optional comparison of the basis, scalar and auxiliary unit, give `build/dyadic.zip` as a positional argument to `verify849.py`. The first computation has one negative symbol at norm 3. The second rescales the line and enumerates two primitive charts in each of the three dyadic fields. Its three negative signs give the same total. See [the review](review.md) for what the calculations share.

### Lean and document sources

```sh
python3 konavle/check_lean.py
python3 konavle/check_paper.py
(cd konavle && shasum -a 256 -c SHA256SUMS)
tectonic --outdir build konavle/konavle-exclusion.tex
python3 konavle/build_ru.py build/konavle-exclusion-ru.docx
```

The [Lean 4 source](Cover849.lean) and [checksums](SHA256SUMS) accompany the article. The [axiom report](lean-audit.txt) covers 104 statements in five files, including 12 added here. The theorem `Cover849.all_four` combines the residual alternatives with the four obstruction implications. Its hypotheses include abstract group and localization data, initial divisibility, local division, reciprocity and the arithmetic interpretation of the words. Lean checks the finite and abstract steps. The number fields, uniform estimates, divisor theory and source sieve are proved outside Lean. No Lean theorem settles the unrestricted problem.

The [manuscript check](check_paper.py) requires `pypdf` and `fonttools` for decoding the signed integers in the TeX fonts. The [Russian document builder](build_ru.py) requires `python-docx` and `lxml`. The Russian PDF was rendered from the editable Word file. The paper date is the planned revision date. Calculations and manuscript checks were performed on 12 December 2026. AI tools assisted with derivation, implementation and exposition. No priority claim or external peer review is implied.

## По-русски

[Теорема 1](konavle-exclusion-ru.pdf) даёт все решения двух уравнений семейства Konavle. С учётом знаков получаются 32 тройки. Каждая даёт ноль среди членов, совпадение двух членов или неопределённую пару при уже нулевом члене. Полное доказательство использует [английский текст](konavle-exclusion.pdf), три арифметических приложения и предыдущие записки, перечисленные выше. [Редактируемая версия](konavle-exclusion-ru.docx?raw=1) содержит краткое русское изложение. Общая задача о рациональной диофантовой семёрке остаётся открытой.
