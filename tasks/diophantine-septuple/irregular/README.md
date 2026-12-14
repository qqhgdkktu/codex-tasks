# Four-cycles and irregular extensions in rational Diophantine septuples

**Mikita Aharodni · 13 December 2026 · Research note for technical review**

Can seven distinct nonzero rationals make all 21 products plus one rational squares? The general question remains open. This note proves a six-edge bound when the regular-quintuple graph has a four-cycle. It also gives a necessary irregular-base condition for every septuple and excludes a bounded range of outside triples, without bounding the four other entries.

[Preprint](four-cycles.pdf) · [LaTeX](four-cycles.tex) · [По-русски](RESULT-RU.md) · [Reproduction archive](four-cycles-reproduction.zip?raw=true) · [Checksums](SHA256SUMS)

Run the commands below from the root of the extracted reproduction archive. It contains the directory layout, inputs and recorded results used for this paper.

## Exact checks

Run the following from the root of the unpacked archive. The reference environment used SageMath 10.10, Python 3.13, Lean 4.36.0 and a C++17 compiler with GMP. A Python interpreter with SageMath installed can replace `sage -python`. The polynomial calculations and parameter sieve do not need a network connection.

```sh
mkdir -p build/replay
sage -python irregular/verify.py
sage -python irregular/seven_cycle.py
sage -python irregular/pivots.py build/replay/pivots.json --full
cmp irregular/pivots.json build/replay/pivots.json
sage -python irregular/rank_zero.py
sage -python irregular/chart.py irregular/pivots.json
lean irregular/Irregular.lean
```

- Theorem 1 uses the 298 labelled extensions of a fixed four-cycle, 36 symmetry classes, rational resultants, a rational-root test and one residual 2-adic argument. Read Sections 2–4 together with `verify.py`. The script checks supporting inequalities for all valuations using their affine dependence on the integer n.
- Theorem 2 uses an exact ideal-membership identity. The seven-cycle calculation assumes all seven independent triples have regular complements. It does not exclude every seven-cycle. Section 5 contains the proof of Theorem 3.
- Theorem 4 is an algebraic equivalence under its stated starting conditions. The 120 examples from `chart.py` test the formulas. They cannot establish the equivalence on their own.
- Theorem 5 uses the full sieve, the prime exclusions, and two analytic rank-zero certificates. Running `python3 irregular/pivots.py irregular/pivots.json` without `--full` checks the listed obstructions and a small control only. The bound 10,000 is on c and max(i,j) in Section 7. It is not a bound on the height of each entry.
- Lean checks twelve auxiliary statements. The printed dependencies are drawn from `propext`, `Classical.choice` and `Quot.sound`. The elimination, graph argument and rank certificates require the mathematical text and the other computations.

## Independent sieve

Use GCC or Clang with a 128-bit integer type. Supply the GMP include and library paths if they are outside the compiler defaults.

```sh
c++ -std=c++17 -O3 irregular/count.cpp -lgmp -o build/replay/count
build/replay/count > build/replay/counted.log
python3 irregular/crosscheck.py irregular/pivots.json build/replay/counted.log
```

The two counters in the C++ output cover the preliminary range (5000,7000) and the final one (10000,10000). All listed rows refer to the final range. The independent enumeration uses direct tests of sums of two squares. The Python version uses Euclid's parametrization. The comparison checks the full list and all radicands in the example on page 10.

## Finite calibration

The input scripts use the two public supplements identified in references 13 and 14. They download the archives with curl if missing, then verify the SHA-256 values of the specified CSV members. The supplementary experiment also uses the included earlier project controls. The input archives are not redistributed here.

```sh
python3 irregular/prepare.py build/replay
sage -python irregular/search.py build/replay/seeds.txt regular,four,sum,quartic,half build/replay
python3 irregular/check_search.py build/replay
```

The search uses gmpy2. Both six-element subsets of every 20-square control are included as seeds. The Fraction-based checker verifies all recorded near hits. It cannot certify the absence of further hits without a replay of the search. CPU times in the reference log are machine dependent.

## Document and provenance

```sh
tectonic -o build/replay irregular/four-cycles.tex
shasum -a 256 -c SHA256SUMS
```

Tectonic may need its standard package cache. The manifest covers the supplied files except itself. The recorded PDF and rebuilt PDF can have different creation dates. See the [original question](https://epoch.ai/frontiermath/open-problems/diophantine-septuple) and the bibliography on page 13 for prior work. AI tools assisted with the arguments, code, testing and writing. The note has not received external peer review.
