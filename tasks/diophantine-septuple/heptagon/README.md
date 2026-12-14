# A 3-adic obstruction to heptagonal Diophantine septuples

**Mikita Aharodni · 13 December 2026 · Research note for technical review**

Can seven distinct nonzero rationals make all 21 products plus one rational squares? The general question remains open in this work. The seven cyclic regularity equations have no nondegenerate solution over the 3-adic numbers, even without the pairwise square conditions. Combined with the preceding graph theorem, this gives at most six regular quintuples. A hypothetical septuple has at least five irregular quartets each admitting three mutually compatible irregular fifths. Two such quartets share three entries.

[Preprint](heptagon.pdf) · [LaTeX](heptagon.tex) · [По-русски](RESULT-RU.md) · [Reproduction archive](heptagon-reproduction.zip?raw=true) · [Checksums](SHA256SUMS) · [Источники](FORUMS-RU.md)

Run the commands below from the root of the extracted reproduction archive. It contains the directory layout, inputs and recorded results used for this paper.

## Scope

All signs are allowed and a radicand may vanish in the original problem. A regular quintuple satisfies an additional polynomial equation. No lower bound on their number is assumed. The local theorem excludes the heptagon. The global bound uses Theorem 1 of the [previous note](../theta/regular-quintuples.pdf), including its [four-cycle input](../irregular/four-cycles.pdf).

[Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf) and [FrontierMath](https://epoch.ai/frontiermath/open-problems/diophantine-septuple) give the original question. See [rStation 45](https://rstation.ai/problems/diophantine_septuple/papers/45) for the conditional geometric approach. Section 11 tests a forum proposal on finite data. The cases with 20 squares out of 21 are controls.

## Replay

Run from the root of the unpacked archive. The reference environment is Python 3.13, SageMath 10.10 with pplpy and Lean 4.36.0 with Std. The main partition and graph enumeration use only the Python standard library. The second pass has separate graph generation, algebraic expansion and feasibility code.

```sh
shasum -a 256 -c SHA256SUMS
python3 heptagon/partition.py
python3 heptagon/bases.py
sage -python heptagon/identities.py
sage -python heptagon/audit.py
lean heptagon/Heptagon.lean
```

The two local partitions have different cell counts. Compare the three covering families, the 52 sign words, and the 5, 5, 18 and 100 marked graph orbits. The last row has 55 remaining assignments before the final contradictions. The [Lean log](logs/lean.log) gives the statement types and dependencies for 18 auxiliary results. The passage to valuations, the finite partitions and the complete theorems remain outside Lean. For the earlier eliminations and descent arguments see the [separate replay instructions](../theta/README.md).

Only the controls need two public supplements. Without local input paths the scripts read the pinned CSV members via curl, check their hashes and execute no external code.

```sh
python3 heptagon/controls.py
sage -python heptagon/group.py
```

For offline use pass the [155 v1](https://rstation.ai/problems/diophantine_septuple/papers/155) and [191 v2](https://rstation.ai/problems/diophantine_septuple/papers/191) supplement ZIP paths in that order to controls.py. The group-law check takes just the first path. It compares all signed solutions with rational interpolation separately on each of 920 curves. The supplements are not redistributed. A Sage-enabled Python interpreter can replace `sage -python`. Rebuild with `mkdir -p build && tectonic -o build heptagon/heptagon.tex`.

AI tools assisted with research, code, tests and writing. No external peer review or priority claim is implied.
