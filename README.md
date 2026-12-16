# Mathematical Proofs · Research branch

[Return to the published catalogue](https://github.com/qqhgdkktu/mathematical-proofs)

Preprints by [Mikita Aharodni](https://mikitaaharodni.com/research/), curated with **OpenAI Codex**. Each problem page links the original question to a written argument, computational checks and the precise scope of formal verification in Lean 4. These preprints are unrefereed.

[Research catalogue](CONTENTS.md) · [English papers](#english-papers) · [Verification guide](docs/verification.md) · [Research in progress](#research-in-progress) · [CSL-JSON](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/papers.json)

## Results

| Problem | Result and scope | Verification |
| --- | --- | --- |
| [SubsetConnectivity and phylogenetic star covers](tasks/tree-covers/) | The [proposed proof](tasks/tree-covers/proof/proof.md) gives a minimum of **c(n) = n − 2** spanning trees for n ≥ 4. Every nonempty vertex subset must induce a connected subgraph in at least one tree. For shortest cherry-picking sequences, see [Kollmann, Murakami and Suzuki, §7](https://arxiv.org/abs/2608.19916v2). | 🟡 [Partial Lean proof](tasks/tree-covers/lean/) · [Finite check of c(9) = 7](tasks/tree-covers/checks/independent.md) |
| [Qubit depolarizing channel capacity (C11)](tasks/depolarizing-threshold/) | For three uses and arbitrary complex inputs, the [quadratic test](tasks/depolarizing-threshold/reports/three-use-threshold-en.pdf) has threshold **q₃ ≈ 0.22139222157712458** in total Pauli error probability. The general quantum capacity threshold remains open. [Open Quantum Problems C11](https://openquantumproblems.com/p/C11) | 🟢 [Partial Lean proof](tasks/depolarizing-threshold/README.md#lean-statements-and-scope) · [Computer-assisted proof](tasks/depolarizing-threshold/COVER-AUDIT.md) |
| [Rational Diophantine septuples (FrontierMath)](tasks/diophantine-septuple/) | The [Konavle equations](tasks/diophantine-septuple/konavle/konavle-exclusion.pdf) yield **32 rational affine solutions**, all degenerate. The [extension papers](tasks/diophantine-septuple/unbounded/extensions.pdf) exclude **66 fixed sextuples** at all heights. The [quadratic height argument](tasks/diophantine-septuple/quadratic3457/quadratic.pdf) covers S3457, the last of the 67 rows, and four more examples. [Dujella’s general D(1)-septuple problem](https://dujella.github.io/pdf/open2.pdf#page=9) remains open. | 🟢 [Partial Lean proofs](tasks/diophantine-septuple/formal/) · [SageMath and other checks](tasks/diophantine-septuple/AUDIT.md) |

## Research in progress

The [research branch](https://github.com/qqhgdkktu/mathematical-proofs/tree/research) holds working papers and candidate arguments.

- **Triangular pairs with split prime factors.** For almost all primes in each of the classes 1 and 7 modulo 8, the proposed proof forces every third entry to be divisible by the square of the parameter. This excludes a fourth entry by the two-entry obstruction. The [height argument](tasks/triangular-split/height/) bounds the number of parameters admitting an extension and gives a computer-assisted exclusion for all 999 odd parameters from 3 to 1999. ⬜ No Lean formalization. [Divisibility argument and checks](tasks/triangular-split/)
- **Gyárfás–Lehel tree packing.** A proposed construction packs a caterpillar with paths of all smaller orders when the spine has at least two vertices and each carries at least one leaf. The general tree packing conjecture remains open. ⬜ No Lean formalization. [Argument and finite checks](tasks/gyarfas-lehel/)
- **Rational Diophantine 7-tuples.** The [product triples and affine obstructions note](https://github.com/qqhgdkktu/mathematical-proofs/tree/research/tasks/diophantine-septuple/affine/) adds six fixed exclusions to the 66 above. The [S3457 study](https://github.com/qqhgdkktu/mathematical-proofs/tree/research/tasks/diophantine-septuple/torsion3457/) gives necessary conditions for a seventh entry. A [further descent](https://github.com/qqhgdkktu/mathematical-proofs/tree/research/tasks/diophantine-septuple/mixed3457/) finds a vanishing Cassels–Tate pairing and an eight-Selmer group of order 8192. For S3457 the [denominator sieve](tasks/diophantine-septuple/density3457/) leaves only primes at least 47,947. The [fixed-triple paper](tasks/diophantine-septuple/fixed-triple/) strengthens the size bounds for S3457 and proves a conditional finiteness statement. The [global pairing at the next step](tasks/diophantine-septuple/global3457/) also vanishes. The 16-Selmer group has order 65,536. The rank remains between one and three. [Open question](https://github.com/qqhgdkktu/mathematical-proofs/issues/1)

- **Degree-512 fields for S3457.** The [field equations and norm tests](tasks/diophantine-septuple/upper3457/) give a criterion using thirteen fields. The proposed products pass at 701 finite places and at infinity but fail at 5167. The [finite obstruction](tasks/diophantine-septuple/upper3457/fields.pdf#page=7) excludes every recombination of the 408 elements tested. The next global pairing is unknown.
- **Local signs and quadratic divisors for S3457.** [Eight local tests](tasks/diophantine-septuple/sign3457/) select orbit 87 among the 256 candidates in the relative descent. A [descent on the two conjugate points](tasks/diophantine-septuple/point3457/) excludes the seven remaining field and class pairs through absolute squarefree radicand ten billion. The [norm factors](tasks/diophantine-septuple/fibres3457/) are an intermediate step towards the next Cassels–Tate pairing. The extension problem remains open.

## English papers

Each title opens the PDF. The TeX links give the source as plain text. The [catalogue](CONTENTS.md) links to the original questions, Russian editions and verification records.

### Graph theory and quantum information

| Paper | Source |
| --- | --- |
| [The Minimum Number of Trees Covering Every Vertex Subset](tasks/tree-covers/docs/tree-covers-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/tree-covers/docs/tree-covers-en.tex) |
| [The Exact Three-Use Quadratic Threshold for the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/three-use-threshold-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/depolarizing-threshold/paper/unrestricted.tex) |
| [The Parity Threshold for Three Uses of the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/three-use-parity-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/depolarizing-threshold/paper/parity.tex) |
| [Positivity of the Quantum Capacity of the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/depolarizing-threshold-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/depolarizing-threshold/paper/preprint.tex) |

<details>
<summary><strong>Rational Diophantine septuples · Konavle and rank obstructions</strong></summary>

| Paper | Source |
| --- | --- |
| [Rational points on the Konavle curve of almost Diophantine septuples](tasks/diophantine-septuple/konavle/konavle-exclusion.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/konavle/konavle-exclusion.tex) |
| [Division by Powers of Two on Four Konavle Covers](tasks/diophantine-septuple/report/konavle.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/report/konavle.tex) |
| [A quartic with unit leading coefficient on the Konavle cover 561](tasks/diophantine-septuple/case561/konavle-561.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/case561/konavle-561.tex) |
| [A local–global obstruction on the Konavle cover 769](tasks/diophantine-septuple/case769/konavle-769.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/case769/konavle-769.tex) |
| [Three failures of the Hasse principle on the Konavle cover 4096](tasks/diophantine-septuple/case4096/konavle-4096.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/case4096/konavle-4096.tex) |
| [Height Bounds and Rank Obstructions for Rational Diophantine Septuples](tasks/diophantine-septuple/report/diophantine-septuple-en.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/report/diophantine-septuple-en.tex) |
| [A Dense Family of Forbidden Ratios for Rational Diophantine Quadruples](tasks/diophantine-septuple/report/prime-ratios.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/report/prime-ratios.tex) |

</details>

<details>
<summary><strong>Rational Diophantine septuples · Regular quintuples and extensions</strong></summary>

| Paper | Source |
| --- | --- |
| [An Antipodal Quintuple and Restrictions on Rational Diophantine Septuples](tasks/diophantine-septuple/general/antipodal.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/general/antipodal.tex) |
| [Four-Cycles and Irregular Extensions in Rational Diophantine Septuples](tasks/diophantine-septuple/irregular/four-cycles.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/irregular/four-cycles.tex) |
| [Regular Quintuples in Rational Diophantine Septuples](tasks/diophantine-septuple/theta/regular-quintuples.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/theta/regular-quintuples.tex) |
| [A 3-Adic Obstruction to Heptagonal Diophantine Septuples](tasks/diophantine-septuple/heptagon/heptagon.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/heptagon/heptagon.tex) |
| [A Common Triple in Rational Diophantine Septuples](tasks/diophantine-septuple/core/core.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/core/core.tex) |
| [A Numerator Bound for a Seventh Rational Diophantine Entry](tasks/diophantine-septuple/last-pair/last-pair.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/last-pair/last-pair.tex) |
| [Local and global obstructions to extending rational Diophantine sextuples](tasks/diophantine-septuple/unbounded/extensions.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/unbounded/extensions.tex) |
| [A divisibility condition on the Jacobian of a rational Diophantine sextuple](tasks/diophantine-septuple/rank3457/descent.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/tasks/diophantine-septuple/rank3457/descent.tex) |

</details>

### Working papers

The [research bibliography](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/papers.json) includes the following working papers.

| Paper | Source |
| --- | --- |
| [Quadratic height obstructions for five rational Diophantine sextuples](tasks/diophantine-septuple/quadratic3457/quadratic.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/quadratic3457/quadratic.tex) |
| [Octic norm classes for the Diophantine sextuple S3457](tasks/diophantine-septuple/ideals3457/ideals.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/ideals3457/ideals.tex) |
| [Successive norm lifts for S3457 by prescribed prime ideals](tasks/diophantine-septuple/ray3457/ray.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/ray3457/ray.tex) |
| [Torsion and elliptic orbits for the rational Diophantine sextuple S3457](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/torsion3457/orbits.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/torsion3457/orbits.tex) |
| [An eight-descent on the genus-two Jacobian of S3457](https://github.com/qqhgdkktu/mathematical-proofs/blob/research/tasks/diophantine-septuple/mixed3457/mixed.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/mixed3457/mixed.tex) |
| [Denominator primes in a family of rational Diophantine sextuples](tasks/diophantine-septuple/density3457/density.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/density3457/density.tex) |
| [Rational Diophantine septuples through a fixed triple](tasks/diophantine-septuple/fixed-triple/triple.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/fixed-triple/triple.tex) |
| [Explicit norm lifts in seven degree-32 fields for the Diophantine sextuple S3457](tasks/diophantine-septuple/tower3457/norms.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/tower3457/norms.tex) |
| [A global Cassels–Tate pairing and the 16-Selmer group of the Jacobian attached to S3457](tasks/diophantine-septuple/global3457/pairing.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/global3457/pairing.tex) |
| [Relative covers and a norm obstruction for the next descent on S3457](tasks/diophantine-septuple/lift3457/lift.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/lift3457/lift.tex) |
| [Quadratic fields of rational divisor classes on the S3457 Jacobian](tasks/diophantine-septuple/divisor3457/fields.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/divisor3457/fields.tex) |
| [Local signs and quadratic divisors for the Diophantine sextuple S3457](tasks/diophantine-septuple/sign3457/signals.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/sign3457/signals.tex) |
| [Degree-512 fields and norm equations for the Diophantine sextuple S3457](tasks/diophantine-septuple/upper3457/fields.pdf) | [TeX](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/tasks/diophantine-septuple/upper3457/fields.tex) |

## Citation and review

The [CSL-JSON bibliography](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/papers.json) gives the author, date, abstract and direct PDF link for each English paper. Cite the individual paper and the original problem source. For computations, include the commit you checked. For the collection, use [CITATION.cff](CITATION.cff).

[Report a proof gap or suggest a problem](https://github.com/qqhgdkktu/mathematical-proofs/issues) · [Publication rules](AGENTS.md) · [History](HISTORY.md)
