# Independent audit of the rational Diophantine septuple calculations

**Verdict.** The checks below agree with the reported partial results.
They give neither seven distinct nonzero rationals satisfying all 21
conditions nor a proof that no such set exists.

A separate AI reviewer checked the preprint and code before publication
on 12 December 2026. External peer review remains outstanding.
I received the question and working files in a separate context. The
table distinguishes a rerun from a second implementation.
Both can share a mistaken mathematical premise.

## Question and conventions

I checked the [Epoch AI prompt](https://epoch.ai/frontiermath/open-problems/diophantine-septuple).
Its introductory paragraph mentions positive entries. The prompt requires
distinct nonzero rationals, permits both signs, and imposes no diagonal
conditions. Zero is a rational square. All cutoffs here use the inclusive
height $H(a/b)=\max(|a|,b)$ for coprime integers with $b>0$.

## Reproduced results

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

## Mathematical review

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

## Lean and manuscript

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
