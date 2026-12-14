# Result catalogue

The [verification guide](docs/verification.md) explains the Lean marks and links to the checks.

## Discrete mathematics

### SubsetConnectivity and phylogenetic star covers

- **Question.** How many spanning trees on the same labels are needed so that every nonempty vertex subset induces a connected subgraph in at least one tree? [Kollmann, Murakami and Suzuki, arXiv:2608.19916v2, §7](https://arxiv.org/abs/2608.19916v2)
- **Result.** Mikita Aharodni's preprint proposes the exact minimum c(n) = n − 2 for n ≥ 4. A separate finite computation yields c(9) = 7.
- **Verification.** Lean proves the general upper bound and checks selected lower-bound steps. The topology and chain-map construction in the general lower bound are in the written argument. Review to date is AI-assisted.
- **Materials.** [Problem page](tasks/tree-covers/) · [Proof](tasks/tree-covers/proof/proof.md) · [English PDF](tasks/tree-covers/docs/tree-covers-en.pdf) · [Russian PDF](tasks/tree-covers/docs/tree-covers.pdf) · [Lean scope](tasks/tree-covers/lean/README.md) · [Finite search](tasks/tree-covers/search/README.md)

### Gyárfás–Lehel tree packing

- **Question.** Can any tree on n vertices be packed in Kₙ together with a path of each order from 2 to n−1? [Gyárfás, Conjecture 3.1, p. 6](https://real.mtak.hu/162708/1/ejc40.pdf#page=6)
- **Partial result.** A proposed construction handles any spine on at least two vertices with one or more leaves at each vertex. A label budget also covers some profiles with interior zeros.
- **Verification.** Written self-audit and two finite implementations obtained in the same Codex session. Independent review and Lean formalization remain outstanding.
- **Materials.** [Problem page](tasks/gyarfas-lehel/) · [Argument and literature comparison](tasks/gyarfas-lehel/CATERPILLARS.md) · [Checks](tasks/gyarfas-lehel/#reproduction) · [Upstream discussion](https://github.com/1337isnot1337/solved-conjectures/issues/2327)

## Quantum information

### Qubit depolarizing channel capacity (C11)

- **Question.** At what total Pauli error probability does the unassisted qubit depolarizing channel lose positive quantum capacity? [Open Quantum Problems C11](https://openquantumproblems.com/p/C11)
- **Result.** Mikita Aharodni's preprint gives the exact threshold of the quadratic test on three uses of the channel with arbitrary complex inputs. The general capacity threshold remains open.
- **Verification.** The proof for three uses combines a written argument with exact finite calculations and partial Lean 4 formalization. Review to date includes a separate AI-assisted check.
- **Materials.** [Problem page](tasks/depolarizing-threshold/) · [English PDF](tasks/depolarizing-threshold/reports/three-use-threshold-en.pdf) · [Russian PDF](tasks/depolarizing-threshold/reports/three-use-threshold.pdf) · [Audit](tasks/depolarizing-threshold/COVER-AUDIT.md) · [Lean scope](tasks/depolarizing-threshold/README.md#lean-statements-and-scope)

## Number theory

### Rational Diophantine septuples

- **Question.** Can seven distinct nonzero rationals make all 21 products of two different entries plus one rational squares? Both signs and a zero square are allowed. [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9) · [FrontierMath](https://epoch.ai/frontiermath/open-problems/diophantine-septuple)
- **Results.** Mikita Aharodni’s preprints classify the 32 rational affine solutions of the Konavle equations. All are degenerate. They exclude every nonzero extension of 66 fixed sextuples, without a height bound. A [working note](tasks/diophantine-septuple/affine/) adds six further examples. The general problem and the case S3457 remain open.
- **S3457.** The [new sieve](tasks/diophantine-septuple/torsion3457/orbits.pdf) forces more than $10^{10446}$ decimal digits in the numerator of any seventh entry. Its existence would force the 83-adic logarithmic dimension of the genus-49 Jacobian to be 49. The proven lower bound is 48. [Source and checks](tasks/diophantine-septuple/torsion3457/) · [Русское изложение](tasks/diophantine-septuple/torsion3457/RESULT-RU.md)
- **Verification.** Written arguments, exact computations and selected Lean 4 proofs. The rank bounds, number fields and descent calculations require separate checks. Review to date includes AI-assisted audits.
- **Materials.** [Problem page](tasks/diophantine-septuple/) · [Konavle proof](tasks/diophantine-septuple/konavle/konavle-exclusion.pdf) · [Russian summary](tasks/diophantine-septuple/konavle/konavle-exclusion-ru.pdf) · [Word](tasks/diophantine-septuple/konavle/konavle-exclusion-ru.docx?raw=true) · [Fixed sextuples](tasks/diophantine-septuple/unbounded/extensions.pdf) · [S3457](tasks/diophantine-septuple/rank3457/descent.pdf) · [Open question](https://github.com/qqhgdkktu/codex-tasks/issues/1)
