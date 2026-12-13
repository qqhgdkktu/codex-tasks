# A common triple in rational Diophantine septuples

**Mikita Aharodni · 13 December 2026 · Research note for technical review**

Can seven distinct nonzero rationals make all 21 products plus one squares? This work leaves the existence question open. A putative septuple has a common triple over which all four fourths are irregular and at most one pair gives a regular quintuple. The proof uses two earlier bounds and an exhaustive local calculation without a height cutoff. Either sign and zero radicands are allowed.

[Preprint](core.pdf) · [LaTeX](core.tex) · [По-русски](RESULT-RU.md) · [Reproduction archive](core-reproduction.zip?raw=true) · [Checksums](SHA256SUMS) · [Audit](AUDIT.md)

Run the commands below from the root of the extracted reproduction archive. It contains the directory layout, inputs and recorded results used for this paper.

## What is proved

1. **Theorem 1** restricts the search for a rational Diophantine 7-tuple, also called a rational D(1)-septuple. For a triple T keep compatible fourths that are irregular over T. Call a compatible edge plain if the two entries with T form an irregular quintuple. A septuple exists exactly when some plain edge has two common plain neighbours that are themselves compatible. See the diagram and corollary on page 11.
2. **Theorem 2** proves a sharp slope height of 176 for recovering one specified known almost septuple from the first three entries of AS086 in a particular elliptic-curve span. Its failing pair remains a nonsquare.
3. **Theorem 3** concerns the 92 controls only. The genus-17 Jacobian in each row has rank at least 63. Every positive-genus quotient by coordinate sign changes fails the classical rank-below-genus hypothesis. [Row bounds](search/newtest/rank-bounds.csv) and [independent certificates](logs/factors5.log) are included.

[rStation 160](https://rstation.ai/problems/diophantine_septuple/papers/160) previously proved the Chabauty obstruction on these same 92 curves, including a stronger statement for abelian quotients. The [row comparison](search/newtest/compare160.csv) shows an increase in the certified lower bound in 91 rows, with one tie. To reproduce it, download the [version 1 supplement](https://rstation.ai/api/v1/papers/diophantine_septuple_160/versions/1/supplement) as `160-supplement.zip` and run `python3 core/search/newtest/compare160.py 160-supplement.zip`. The program checks the catalogue hash and matches every row by its identifier.

The source question appears in [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf) and [FrontierMath](https://epoch.ai/frontiermath/open-problems/diophantine-septuple). The two inputs to Theorem 1 are [the earlier heptagon note, Theorem 2](../heptagon/heptagon.pdf) and [rStation 164 v2, Theorem 2](https://rstation.ai/problems/diophantine_septuple/papers/164). These inputs are research manuscripts. The two control data sets are the supplements to [155 v1](https://rstation.ai/problems/diophantine_septuple/papers/155) and [191 v2](https://rstation.ai/problems/diophantine_septuple/papers/191).

## Reproduce the local proof

Run from the extracted archive root, with assertions enabled. Use a SageMath 10.10 environment with its Python executable on PATH. The runs used Python 3.13, pplpy 0.8.10, z3-solver 5.5.0.0, cvc5 1.5.0 and Lean 4.36.0. If the solver wheels are installed separately, expose them on PYTHONPATH. A TeX build uses Tectonic.

```sh
export SAGE_PY="$(command -v python)"
shasum -a 256 -c SHA256SUMS
mkdir -p work
python core/covers.py >work/cells.jsonl
cmp work/cells.jsonl logs/cells.jsonl
python core/local_check.py work/cells.jsonl
python core/local_check.py work/cells.jsonl --cvc5
python core/audit_local.py work/cells.jsonl
"$SAGE_PY" core/audit_cover.py work/cells.jsonl
"$SAGE_PY" core/identities.py
lean core/Core.lean
tectonic -o work core/core.tex
```

The two local routines must cover all 653 cells. The polyhedral audit verifies the inclusion of its independently obtained integer order vectors. Lean checks 15 auxiliary statements. The finite enumeration, preceding bounds and arithmetic geometry are outside this formalization.

## Reproduce the data checks

The first three programs need no outside tables. Download only the two CSV members as described in the [extension report](search/REVIEW.md) into a directory named data at the archive root. The programs check the source digests. The additional search uses PARI 2.17.4 through cypari2 and gmpy2 2.3.2.

```sh
python core/search/small.py
"$SAGE_PY" core/search/as086_sage.py
python core/search/explicit.py
ROOT="$PWD"
DATA="$ROOT/data"
N="$ROOT/core/search/newtest"
cd work
"$SAGE_PY" "$N/ranks.py" "$DATA/bank.csv"
cmp rank-bounds.csv "$N/rank-bounds.csv"
"$SAGE_PY" "$N/audit_factors.py" "$DATA/bank.csv" "$N/.." --matrices >factors5.log
python "$N/common_neighbours.py" "$DATA/bank.csv"
python "$N/calibration.py" "$DATA/bank.csv"
cd "$N"
python audit.py "$DATA"
python check_extra.py "$DATA"
python check_halves.py "$DATA"
```

For full graph regeneration use a working copy of the search directory and follow the [finite search protocol](search/newtest/RESULTS.md). The rank certificates can be regenerated with `jacobian.py bank.csv` and `quartics.py bank.csv --generate` on standard output. The cubic data are regenerated by the relation and direction programs in the parent directory.

AI tools assisted with analysis, code and writing. No external peer review or priority claim is implied.
