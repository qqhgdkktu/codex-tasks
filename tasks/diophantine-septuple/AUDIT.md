# Verification of the rational Diophantine septuple calculations

[Current checks](#second-edition) · [Commands](#verification-commands) · [First edition](#first-edition-audit-retained-for-provenance)

## Second edition

The revision is dated 14 December 2026. The checks were run on 12 December 2026.

The general existence problem remains open. The [Konavle classification](konavle/konavle-exclusion.pdf) covers the second Croatian construction without a height bound. The [review](konavle/review.md) explains the independent implementations, shared inputs and limits of the checks. The [full run](konavle/verification.txt) covers 32 programs, including the dyadic calculation on 849 and the alternate Kummer computation. All 35 damaged certificate tests were rejected. The English Konavle paper has 11 pages and the Russian summary has 7. The [Word source](konavle/build_ru.py) generates 19 native math objects and two footnotes.

The [paper index](report/) identifies the lemmas established in the three arithmetic appendices. The last section below records the checks on the first edition.

* [Prime specializations](obstruction/prime_patterns.py) reproduce counts
  1, 9, 198 and 7,489 for the four cutoffs. The two split-descent programs
  agree on all 7,489 examples, with subclass counts 2,561, 2,440 and
  2,488. The analytic input in the proof of Theorem 3A is the theorem of
  Green and Tao. The convex-region estimate for the additional square
  family plays no part in this asymptotic.
* [Six additional lifts](families/dyadic.py) use 52 distinct primes.
  They exclude 448 odd shifts on each of five steps and 3,584 on the
  last. The new modulus is 64 times the prior one. The resulting lower
  bound on the number of digits of the numerator or denominator of the
  second member is now $10^{115}$ in this family.
* [Cover 849](families/mask849.py) was checked both with the printed
  numbers and with the pinned JSON data. The 29-column constraint
  matrix has rank 21. The seven vectors and the supplied trivial relation
  span its kernel. The local torsion preimage is 0, 1, 72 and 73.
  Independent affine addition and the doubled abscissa formula both
  give 40 eligible points out of 288. The repeated division in §6.3
  accounts for all local points killed by four. Merely allowing the
  points killed by two in that step would not suffice.
* [SageMath 10.10](families/REPRODUCE.md) gave rank 3, torsion order 2
  and saturation index 1 on the rational source. Its group computations
  at 33 cover–place pairs gave the same ten lists at each pair as the
  elementary reduction code. An [exhaustive scan](independent/konavle/scan.cpp)
  examined 26,307,329 abscissas in these reductions, counting a place
  again when used for another cover. There were 26,292,320 points
  including the points at infinity. Six further reductions were checked
  separately by direct multiplication and differential addition.
* A fresh run of the support and descent programs gave the same six
  records, including bases and constraint matrices, as the pinned
  dyadic data. Exact Hilbert symbols and a separate square test in the
  quadratic algebra gave the same four cosets for each label. The latter
  check reuses the base local arithmetic. The [field check](independent/konavle/field.py)
  verifies the irreducibility test at 83, all 15 quartic coefficients
  and the word and pairing row for 849.
* The [supplement](report/konavle.pdf) assumes the stated source congruence,
  assignment of classes, global upper spaces and, for 849, the pairing
  obstruction. Matching computations do not prove completeness of the
  descent. The supplement gives five necessary quartics. The notes on
  [769](case769/konavle-769.pdf), [561](case561/konavle-561.pdf) and
  [4096](case4096/konavle-4096.pdf) exclude all five quartics independently
  of those hypotheses. These were the hypotheses at the stage of those notes.
  The classification proves the inputs and treats [849 directly](konavle/verify849.py).
* The [769 audit](case769/AUDIT.md) covers the conic points, the two
  implementations of the local arithmetic and seven negative controls.
  All 14 new [Lean results](case769/Obstruction.lean) were checked.
  The [report](case769/lean-audit.txt) repeats 29 of the earlier statements.
* The [561 audit](case561/AUDIT.md) checks 12 finite places for the
  quartic and 15 for the auxiliary curve. Two calculations of the local
  symbols agree. Both use SageMath number-field arithmetic. Seven altered
  inputs were rejected. The [third Lean report](case561/lean-audit.txt)
  includes 43 prior statements and [11 new ones](case561/Cover561.lean).
* The [4096 audit](case4096/AUDIT.md) covers 48 finite lifts on the three
  targets and 39 on the two auxiliary curves. Two SageMath programs give
  the same six products. The fault tests reject eleven altered inputs.
  The [fourth report](case4096/lean-audit.txt) repeats 54 statements and
  adds [38 new ones](case4096/Cover4096.lean). The four reports together
  cover 160 distinct statements in nine files. The [fifth report](konavle/lean-audit.txt)
  adds [12 statements on 849](konavle/Cover849.lean) and repeats 92. The total is 172 in ten files.
* [Lean](formal/) checks 97 statements in six files. The 73 added
  statements include the control of torsion, global sign, local depth
  implication and conditional residual classification. The formalization
  does not construct the number fields or certify the large searches,
  descent, rank and infinitude arguments or solubility of the quartics.
* The revision has 18 A4 pages in each main PDF. The separate notes
  have 3, 9, 5, 5 and 6 pages. The main editable Word file
  contains 47 native math objects and 14 reference notes. The [check
  script](report/check_manuscripts.py) verifies the two moduli, selected
  numerical columns, prime counts, Gibbs example, census and 28 Russian
  versus 27 English link targets. Rendered pages were inspected. These
  checks concern the draft, which has not undergone external peer review.

## Verification commands

From the repository root, use Python 3.10 or later with assertions enabled, a C++17 compiler supporting unsigned 128-bit integers, and Lean 4.36.0 with its standard library. No Mathlib checkout is required.

```sh
python3 -m unittest discover -s tests -v
python3 formal/audit.py
python3 case769/check_lean.py
python3 case561/check_lean.py
python3 konavle/check_lean.py
python3 case4096/check_lean.py
python3 case4096/compare_tables.py
python3 height/check.py
python3 height/extension_tests.py
python3 anchors/check.py --edges anchors/edges-10000000.txt
python3 obstruction/check.py -v
python3 obstruction/prime_patterns.py
python3 families/test_konavle.py -v
python3 families/verify.py
python3 families/dyadic.py
python3 families/mask849.py
```

For the [complete Konavle calculation](konavle/#reproduction), use SageMath 10.10, PARI 2.17.4, a C++17 compiler and Lean 4.36.0. This verifies the digest of the external archive and reads only data from it.

```sh
mkdir -p build
curl -fL 'https://rstation.ai/api/v1/comments/BGzYAqCex9aE5i4I/attachment?revision=14' -o build/dyadic.zip
python konavle/reproduce.py build/dyadic.zip --alternate --lean
```

Individual quartic certificates can also be checked without this download. The instructions for [561](case561/README.md), [769](case769/README.md) and [4096](case4096/README.md) include optional comparisons with the source archives.

```sh
python case561/verify.py --quartics families/quartics.json
python case561/independent.py
python case561/negative.py
python case769/verify.py --quartics families/quartics.json
python case769/independent.py
python case769/negative.py
python case4096/verify.py --quartics families/quartics.json
python case4096/independent.py
python case4096/negative.py
python konavle/verify849.py
python konavle/independent849.py
python konavle/negative849.py
```

The commands above validate the stored census and graph and rerun the family sieve. **Full regeneration** of the large census, all extension searches and the graph is documented separately in [height/](height/README.md#reproduction) and [anchors/](anchors/README.md#reproduce-from-the-repository-root). The [audit](AUDIT.md) records which runs were repeated and which checks used a second implementation.

The command `python3 families/mask849.py` checks the finite tables for that label. The [optional replay](families/README.md#6-conditional-calculation-on-cover-849) reads their source data from the pinned revision of the external archive. For the four covers see the [separate reproduction guide](families/REPRODUCE.md). It distinguishes new calculations in SageMath from a replay of the supplied descent code.

---

## First-edition audit, retained for provenance

The rest of this file applies to the [first edition](https://github.com/qqhgdkktu/diophantine-septuple/tree/d6ca864bd9a12b2b116734feed7d9228cba64646).
Its counts of Lean statements, links and digits refer to those files.


**Verdict.** The checks below agree with the reported partial results.
They give neither seven distinct nonzero rationals satisfying all 21
conditions nor a proof that no such set exists.

A separate AI reviewer checked the preprint and code before publication
on 12 December 2026. External peer review remains outstanding.
I received the question and working files in a separate context. The
table distinguishes a rerun from a second implementation.
Both can share a mistaken mathematical premise.

### Question and conventions

I checked the [Epoch AI prompt](https://epoch.ai/frontiermath/open-problems/diophantine-septuple).
Its introductory paragraph mentions positive entries. The prompt requires
distinct nonzero rationals, permits both signs, and imposes no diagonal
conditions. Zero is a rational square. All cutoffs here use the inclusive
height $H(a/b)=\max(|a|,b)$ for coprime integers with $b>0$.

### Reproduced results

| Calculation | Independent work | Result |
|---|---|---|
| Examples | Evaluated all pairs using exact reduced fractions. Cross-checked the [Gibbs data](https://dujella.github.io/ratio.html) and [equation 15](https://rstation.ai/problems/diophantine_septuple/papers/75). | Gibbs fails only at $(6,7)$ with $1948081/72900$. The signed sextuple passes all 15 pairs, including one zero. |
| [Height census](height/) | Recompiled the project search and matched the full height-5,000 file byte for byte. Checked all eight rows against [paper 9, Table 1](https://rstation.ai/problems/diophantine_septuple/papers/9) and the small direct searches. Separately verified the saved six-element sets and their intersections. | At height 5,000 there are 72 signed sextuples. Of 2,556 intersections, 2,554 are empty and two have one element each. Neither 20 nor 21 square pairs are possible in this box. |
| [Seventh entries](height/extend.py) | Reran the Python search through $10^{12}$ and matched the stored output byte for byte. Also ran a [separate C++ search](independent/extensions.cpp) with a different choice of pivot and congruences. | No extension for any of the 36 sign classes. The C++ control recovered all 216 removed entries. |
| [Anchors −1 and 1](anchors/) | Recompiled the default C++ program and reproduced the edge file byte for byte at $k=10^7$. Separately reconstructed the signed graph from its 5,343 rows and enumerated triangles. | 1,591,579 magnitudes, 1,602,265 edges after restoring signs and opposites, 2,198 triangles and no violations of $x+y+z+xyz=0$. |
| [Equal outer gaps](obstruction/) | Recomputed both tables with [another descent program](independent/rank.py), using different coordinates, a separate local image calculation at 2, and direct enumeration of the symmetric sample. | All 1,146 excluded ratios among 3,043 inputs and all 1,000 symmetric rows agree. The rank bound vanishes for 136 symmetric rows. |
| [Konavle basis](families/) | Recomputed the residue classes, duplication bounds and height box in [a shifted model](independent/basis.py). | The two local lists have 8 and 4 entries. Gram bounds are $1681/2048$ and $8626/2048$. The box contains 115 affine points with 58 distinct abscissas. |
| [Konavle sieve](families/verify.py) | Reran the primary verifier. [Direct addition](independent/grid.cpp) independently tested the lifted triples using the same 736 witness primes. | The ten initial counts, 24 classes modulo 110,880 and eight projected classes agree. Of 162,672,472 lifts across 29 further steps, only the origin for each representative at each step survives. |

The full census rerun used `python3 height/check.py --reference --replay`.
The project tests passed for the input checker, the extension search,
the split descent, and the Konavle arithmetic. The anchor checks included
the small direct comparison through $k=13{,}000$. I ran the default full
anchor build. I did not repeat the optional full alternate-prime build.

The full census and the generation of the anchor edge file used the
project's C++ implementations. My checks of the saved sets and graph alone
could not detect arbitrary omissions. The second extension search uses
the same census and the same elementary denominator conditions, without
the primary numerator divisibility sieve. I ran it with and without
undefined-behavior sanitization. The separate scripts, commands, and
mathematical details are in [independent/](independent/).

### Mathematical review

* I traced both sign choices, the $xy=-1$ case, cancellation in reduced
  fractions, and the height limits in the edge and extension searches.
  A seven-element set with one failed pair would give two sextuples
  sharing five entries. The computed intersections exclude this.
* I checked the primitive right-triangle parametrization for the two
  unit anchors. If all triangles satisfy the stated identity, a fixed
  edge determines its third vertex because $|xy|<1$. This excludes
  four compatible extra entries in that box. Scaling a general pair
  with product $-1$ would change other pair tests.
* For the equal-gap proof I checked the zero-radicand alternatives,
  the order-four point and its coset under doubling, the regular fifth
  formulas, and the exceptional ratio $16/9$, including the rank-zero
  bound at $4/3$. The list has 1,127 ratios incompatible with the
  quadruple itself and 19 that occur in maximal quadruples. A positive
  rank upper bound alone settles nothing.
* I checked the member formulas and final-pair polynomial against
  [Konavle, paper 130 v2](https://rstation.ai/problems/diophantine_septuple/papers/130/v2),
  traced both charts and the torsion translate, and verified the
  conditions for two-isogeny descent and saturation. I checked the
  conversion of the modulus to a canonical height lower bound and the
  cancellation bound 6,912 in the second member. The conclusion
  $H(u),H(x_2)>10^{10^{111}}$ applies only in this family. The remaining
  eight congruence classes contain infinitely many coefficient vectors.

### Lean and manuscript

I ran Lean 4.36.0, inspected the inferred types via `#check` for all 14
theorems, and reran [formal/audit.py](formal/audit.py). The resulting
[axiom report](formal/axioms.txt) matched byte for byte. The dependencies
are confined to `propext`, `Quot.sound`, and `Classical.choice`.
An initial elaboration error in the Konavle multiplication step was fixed
before these successful runs. The open proposition is a definition.

The first manuscript inspection covered the original 14-page edition.
The [revised Russian PDF](report/diophantine-septuple.pdf) now has 11
pages. The [English paper](report/diophantine-septuple-en.pdf) gives
additional proof details in 12 pages. The [Word source](report/build.py)
produces the [editable Russian manuscript](report/diophantine-septuple.docx).
A second reading compared both revised texts with the audited results,
including the 20 printed roots, the height census and the four theorem
statements. An imprecise comment on scaling in the English draft was
corrected. Preserving product $-1$ requires a scaling factor of $\pm 1$.

The release checks covered the rendered pages, the author bylines, and
the links in each edition. Rebuilding the Word file gave identical
contents for its 22 archive components. A [transcription check](report/check_manuscripts.py)
recomputes the example and compares the six census rows. The Russian
PDF and Word contain the same 16 distinct external targets. The English
paper cites the sextuple paper by DOI and omits the additional arXiv
link, leaving 15 targets. These comparisons do not verify continued
availability of external sites.

The manuscript was checked against the theorem types. In particular,
`regular_unique` assumes $x\ne\pm1$, and `last_square` needs the square
condition on the last pair and $n\ne0$ in addition to the defining
equations. These hypotheses were clarified during review.

Lean checks the listed algebraic and finite example statements. It does
not verify the C++ or Python searches, the classical elliptic-curve
results used in the arguments, or either rank or height calculation.
The literature comparison does not amount to a replay of external
proofs such as [the first Croatian family exclusion](https://rstation.ai/problems/diophantine_septuple/papers/128).
