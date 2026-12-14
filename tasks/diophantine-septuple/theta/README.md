# Regular quintuples in rational Diophantine septuples

**Mikita Aharodni · 13 December 2026 · Research note for technical review**

Can seven distinct nonzero rationals make each of the 21 pairwise products plus one a rational square? The question remains open. This note proves that at most seven of the 21 five-element subsets can be regular. Equality requires the regular-quintuple graph to be a heptagon. Only five cyclic patterns for the signs of the 3-adic valuations survive. For each of them we show a limitation of fixed-precision tests on the original polynomials.

[Preprint](regular-quintuples.pdf) · [LaTeX](regular-quintuples.tex) · [По-русски](RESULT-RU.md) · [Reproduction archive](regular-quintuples-reproduction.zip?raw=true) · [Checksums](SHA256SUMS)

Run the commands below from the root of the extracted reproduction archive. It contains the directory layout, inputs and recorded results used for this paper.

## Scope of the proof

An edge joins two entries when the other five satisfy the additional identity (1). The graph has seven vertices even when it has no edges. The five exclusions in Theorem 2 require only distinct nonzero rational entries and the indicated identities. The graph bound uses the separate four-cycle theorem, included in the archive. The inequality does not exclude septuples with few regular quintuples. A zero radicand is allowed in the problem.

The [project snapshot](https://github.com/qqhgdkktu/diophantine-septuple/tree/1aec6bc9a3f6eb42936b76f9fc48bf148f05f27d) predates the new material. See [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf), [FrontierMath](https://epoch.ai/frontiermath/open-problems/diophantine-septuple) and the earlier conditional results in [rStation 61](https://rstation.ai/problems/diophantine_septuple/papers/61) and [rStation 66](https://rstation.ai/problems/diophantine_septuple/papers/66).

## Reproduce the calculation

Use the root of the unpacked archive. The reference environment used SageMath 10.10, Python 3.13, pplpy, a C++17 compiler, FLINT, GMP and Lean 4.36.0 with Std. Supply PREFIX for a nonstandard FLINT installation. If Python already imports sage.all, it can replace sage -python. Use a separate output directory for each simultaneous run.

```sh
shasum -a 256 -c SHA256SUMS
sh theta/build.sh build/replay
sage -python theta/verify.py build/replay
cmp theta/curves.txt build/replay/curves.txt
sage -python theta/ternary.py
sage -python theta/ternary_check.py
sage -python theta/consecutive.py
python3 theta/graphs.py
sage -python prior/irregular/verify.py
lean theta/Windows.lean
```

The main verifier runs both the polynomial elimination and the elliptic identities. The smaller command `sage -python theta/elliptic.py` checks the two maps from the supplied data on its own. Read it with Sections 8–9 for the rank argument. Build the paper with `tectonic -o build/replay theta/regular-quintuples.tex` after creating the output directory. Tectonic needs its package cache. Rebuilt PDFs may differ in timestamps.

## What to check

- The script `models.py` implements the five systems. In T6825 the recovered vertex satisfies both linear equations after specialization. The test allows either coefficient to vanish.
- The script `eliminate.py` uses exact factor products, rational-root exclusions and all shared components. The C++ programs compare interpolation with fixed-degree Sylvester determinants. A missing prime witness, a zero final eliminant or an unexpected curve is a failure.
- The earlier four-cycle proof uses Sections 2–4 of the included prior paper. Its replay covers 298 labelled choices in 36 classes, including one residual 2-adic calculation.
- The two leading-term checks allow the same six cyclic patterns. Their partitions have different cell counts. The script `consecutive.py` excludes one of these words and checks 105 cancellations used in the fixed-precision construction for the remaining five. No pattern asserts local or global existence.
- Lean checks 18 auxiliary statements. The resultants, group-theoretic descent, four-cycle argument and full graph theorem are outside its scope. The log prints the statement types and axiom dependencies.

AI tools assisted with research, code, testing and writing. This note has not received external peer review. The logs are computation records, with no claim of external certification.
