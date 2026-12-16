# Mathematical Proofs · Research catalogue

[English papers and LaTeX sources](README.md#english-papers) · [CSL-JSON bibliography](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/main/papers.json) · [Verification guide](docs/verification.md) · [Working notes](README.md#research-in-progress)

Mikita Aharodni's preprints are grouped by the question they address. The links to the original repositories identify the earlier releases cited in the manuscripts.

## Discrete mathematics

### SubsetConnectivity and phylogenetic star covers

- **Question.** How many spanning trees on the same labels are needed so that every nonempty vertex subset induces a connected subgraph in at least one tree? For a rooted phylogenetic star this is the covering number for shortest cherry-picking sequences. [Kollmann, Murakami and Suzuki, arXiv:2608.19916v2, §7](https://arxiv.org/abs/2608.19916v2)
- **Result.** Mikita Aharodni's preprint proposes the exact minimum c(n) = n − 2 for n ≥ 4. A separate finite computation yields c(9) = 7.
- **Verification.** Lean proves the general upper bound and checks selected lower-bound steps. The topology and chain-map construction in the general lower bound are in the written argument. Review to date is AI-assisted.
- **Materials.** [Problem page](tasks/tree-covers/) · [Proof](tasks/tree-covers/proof/proof.md) · [English PDF](tasks/tree-covers/docs/tree-covers-en.pdf) · [Russian PDF](tasks/tree-covers/docs/tree-covers.pdf) · [Lean scope](tasks/tree-covers/lean/README.md) · [Finite search](tasks/tree-covers/search/README.md)
- **Citation and provenance.** [Citation file](tasks/tree-covers/CITATION.cff) · [Original repository](https://github.com/qqhgdkktu/tree-covers) · [Author’s research page](https://mikitaaharodni.com/research/tree-covers/)

### Gyárfás–Lehel tree packing

- **Question.** Can any tree on n vertices be packed in Kₙ together with a path of each order from 2 to n−1? [Gyárfás, Conjecture 3.1, p. 6](https://real.mtak.hu/162708/1/ejc40.pdf#page=6)
- **Partial result.** A proposed construction handles any spine on at least two vertices with one or more leaves at each vertex. A label budget also covers some profiles with interior zeros.
- **Verification.** The construction and both finite checks came from the same Codex session. The [upstream review](https://github.com/1337isnot1337/solved-conjectures/pull/2379#issuecomment-7710317267) reproduced the Python results. The all-orders argument still awaits independent mathematical review and has no Lean formalization.
- **Materials.** [Problem page](tasks/gyarfas-lehel/) · [Argument and literature comparison](tasks/gyarfas-lehel/CATERPILLARS.md) · [Checks](tasks/gyarfas-lehel/#reproduction) · [Upstream discussion](https://github.com/1337isnot1337/solved-conjectures/issues/2327)

## Quantum information

### Qubit depolarizing channel capacity (C11)

- **Question.** At what total Pauli error probability does the unassisted qubit depolarizing channel lose positive quantum capacity? [Open Quantum Problems C11](https://openquantumproblems.com/p/C11)
- **Result.** For arbitrary complex inputs, the quadratic test satisfies q₄ = q₃ ≈ 0.22139222157712458 and q₃ ≤ q₅ < 0.221702. Here q is the total probability of a nonidentity Pauli error. The capacity lower bound at q₃ relies on a separate transfer argument. The general threshold q∗ remains open.
- **Verification.** The proof for three uses combines a written argument with exact finite calculations and partial Lean 4 formalization. Review to date includes a separate AI-assisted check.
- **Materials.** [Problem page](tasks/depolarizing-threshold/) · [English PDF](tasks/depolarizing-threshold/reports/three-use-threshold-en.pdf) · [Russian PDF](tasks/depolarizing-threshold/reports/three-use-threshold.pdf) · [Audit](tasks/depolarizing-threshold/COVER-AUDIT.md) · [Lean scope](tasks/depolarizing-threshold/README.md#lean-statements-and-scope)
- **[Four Uses Preserve the Three-Use Quadratic Threshold of the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/four-use-en.pdf).** [Source](tasks/depolarizing-threshold/paper/four-use.tex) · [Verification](tasks/depolarizing-threshold/BLOCK-AUDIT.md). The four-use quadratic threshold equals the three-use threshold q₃ ≈ 0.22139222157712458 for arbitrary complex inputs and operators. The proof checks a singular certificate at the endpoint and corrects its residual on the complementary subspace. The unrestricted capacity threshold remains open.
- **[A Five-Use Bound for the Qubit Depolarizing Channel and Tests on Six Uses](tasks/depolarizing-threshold/reports/five-use-en.pdf).** [Source](tasks/depolarizing-threshold/paper/five-use.tex) · [Verification](tasks/depolarizing-threshold/BLOCK-AUDIT.md). For the quadratic criterion, q₃ ≤ q₅ < 0.221702. The upper bound uses two stationarity equations and an integer certificate. Further checks cover product neighbourhoods, cyclic families and finite samples on five and six uses. Whether q₅ = q₃ is open. The [technical appendices in Russian](tasks/depolarizing-threshold/reports/appendices-ru.pdf) cover independent triples, sparse inputs and six-site families with [additional checks](tasks/depolarizing-threshold/audit/appendices/README.md).
- **Finite block length.** For total Pauli error q ≤ 0.2085 the fourth preprint gives positive coherent information at every integer M ≥ 4.2 × 10¹³⁹. Its input shifts the center of [Yi Yu’s modified comb](https://doi.org/10.5281/zenodo.25221988) to 550. The minimum length is unknown. The two spectral computations share FLINT. Lean checks scalar estimates. No independent peer review is claimed.
- **[Shorter Dicke Blocks for the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/dicke-blocks-en.pdf).** [Russian PDF](tasks/depolarizing-threshold/reports/dicke-blocks.pdf) · [Word](tasks/depolarizing-threshold/reports/dicke-blocks.docx?raw=true) · [Proof source](tasks/depolarizing-threshold/paper/dicke.tex) · [Checks and scope](tasks/depolarizing-threshold/DICKE-AUDIT.md) · [Reproduction archive](tasks/depolarizing-threshold/reports/dicke-blocks-reproducible.zip?raw=true)
- **Citation and provenance.** [Citation file](tasks/depolarizing-threshold/CITATION.cff) · [Original repository](https://github.com/qqhgdkktu/depolarizing-threshold) · [Author’s research page](https://mikitaaharodni.com/research/depolarizing-threshold/)

## Number theory

### Triangular pairs with split prime factors

- **Question.** For an odd parameter p and n = (p² − 1)/8, can the pair {n, 2n} extend to a triangular D(n)-quadruple when p has prime factors congruent to 1 or 7 modulo 8?
- **Partial result.** A character test gives non-extendibility for almost all primes in each split class and for fixed powers of integers with a fixed number of split factors. An exact period test decides the underlying divisibility for individual parameters.
- **Verification.** ⬜ Written self-audit and two finite computations. No independent review or Lean formalization.
- **Materials.** [Problem and reproduction](tasks/triangular-split/) · [Proof and prior work](tasks/triangular-split/SPLIT.md) · [Source conjecture](https://arxiv.org/abs/2611.25270v1)

### Rational Diophantine septuples

- **Question.** Does a rational Diophantine 7-tuple exist? A D(1)-septuple consists of seven distinct nonzero rational numbers such that the product of any two, plus one, is a rational square. All 21 pairs must qualify. Both signs and a zero square are allowed. [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9) · [FrontierMath](https://epoch.ai/frontiermath/open-problems/diophantine-septuple)
- **Results.** Mikita Aharodni’s preprints classify the 32 rational affine solutions of the Konavle equations. All are degenerate. They exclude every nonzero extension of 66 fixed sextuples, without a height bound. A [working note](tasks/diophantine-septuple/affine/) excludes six more, bringing the total to 72. The general problem and the case S3457 remain open.
- **S3457.** The [new sieve](tasks/diophantine-septuple/torsion3457/orbits.pdf) forces more than $10^{10446}$ decimal digits in the numerator of any seventh entry. Its existence would force the 83-adic logarithmic dimension of the genus-49 Jacobian to be 49. The proven lower bound is 48. [Source and checks](tasks/diophantine-septuple/torsion3457/) · [Русское изложение](tasks/diophantine-septuple/torsion3457/RESULT-RU.md)
- **Eight-descent.** For the last genus-two quotient of S3457, the [mixed Cassels–Tate pairing](tasks/diophantine-septuple/mixed3457/mixed.pdf) is zero. The eight-Selmer group has order 8192. The rank is still between one and three. [Checks](tasks/diophantine-septuple/mixed3457/AUDIT.md) · [Forcing primes](tasks/diophantine-septuple/mixed3457/FORCING.md) · [По-русски](tasks/diophantine-septuple/mixed3457/RESULT-RU.md)
- **Verification.** Written arguments, exact computations and selected Lean 4 proofs. The rank bounds, number fields and descent calculations require separate checks. Review to date includes AI-assisted audits.
- **Materials.** [Problem page](tasks/diophantine-septuple/) · [Konavle proof](tasks/diophantine-septuple/konavle/konavle-exclusion.pdf) · [Russian summary](tasks/diophantine-septuple/konavle/konavle-exclusion-ru.pdf) · [Word](tasks/diophantine-septuple/konavle/konavle-exclusion-ru.docx?raw=true) · [Fixed sextuples](tasks/diophantine-septuple/unbounded/extensions.pdf) · [S3457](tasks/diophantine-septuple/rank3457/descent.pdf) · [Open question](https://github.com/qqhgdkktu/mathematical-proofs/issues/1)
- **Citation and provenance.** [Citation file](tasks/diophantine-septuple/CITATION.cff) · [Original repository](https://github.com/qqhgdkktu/diophantine-septuple) · [Author’s research page](https://mikitaaharodni.com/research/diophantine-septuple/)
