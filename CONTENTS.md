# Mathematical Proofs · Research catalogue

[English papers and LaTeX sources](README.md#english-papers) · [CSL-JSON bibliography](https://raw.githubusercontent.com/qqhgdkktu/mathematical-proofs/research/papers.json) · [Verification guide](docs/verification.md) · [Working notes](README.md#research-in-progress)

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
- **Verification.** Written self-audit and two finite implementations obtained in the same Codex session. Independent review and Lean formalization remain outstanding.
- **Materials.** [Problem page](tasks/gyarfas-lehel/) · [Argument and literature comparison](tasks/gyarfas-lehel/CATERPILLARS.md) · [Checks](tasks/gyarfas-lehel/#reproduction) · [Upstream discussion](https://github.com/1337isnot1337/solved-conjectures/issues/2327)

## Quantum information

### Qubit depolarizing channel capacity (C11)

- **Question.** At what total Pauli error probability does the unassisted qubit depolarizing channel lose positive quantum capacity? [Open Quantum Problems C11](https://openquantumproblems.com/p/C11)
- **Result.** The quadratic test on three uses of the channel has threshold q₃ ≈ 0.22139222157712458 for arbitrary complex inputs. Here q is the total probability of a nonidentity Pauli error. The preprint uses a transfer argument for the capacity lower bound. The general threshold q∗ remains open.
- **Verification.** The proof for three uses combines a written argument with exact finite calculations and partial Lean 4 formalization. Review to date includes a separate AI-assisted check.
- **Materials.** [Problem page](tasks/depolarizing-threshold/) · [English PDF](tasks/depolarizing-threshold/reports/three-use-threshold-en.pdf) · [Russian PDF](tasks/depolarizing-threshold/reports/three-use-threshold.pdf) · [Audit](tasks/depolarizing-threshold/COVER-AUDIT.md) · [Lean scope](tasks/depolarizing-threshold/README.md#lean-statements-and-scope)
- **Citation and provenance.** [Citation file](tasks/depolarizing-threshold/CITATION.cff) · [Original repository](https://github.com/qqhgdkktu/depolarizing-threshold) · [Author’s research page](https://mikitaaharodni.com/research/depolarizing-threshold/)

## Number theory

### Triangular pairs with split prime factors

- **Question.** For an odd parameter p and n = (p² − 1)/8, can the pair {n, 2n} extend to a triangular D(n)-quadruple when p has prime factors congruent to 1 or 7 modulo 8?
- **Partial result.** A character test gives non-extendibility for almost all primes in each split class and for fixed powers of integers with a fixed number of split factors. An exact period test decides the underlying divisibility for individual parameters.
- **Height bound.** The proposed count of parameters up to H admitting a quadruple is O(H^(2/3+ε)) over all odd parameters and O(H^(1/2+ε)) over primes, for each fixed ε > 0. The [separate range argument](tasks/triangular-split/height/HEIGHT.md) excludes every odd parameter from 3 through 1999, including all 88 split primes where divisibility fails.
- **Verification.** ⬜ [Self-audit and exact checks](tasks/triangular-split/height/AUDIT.md). The range result is computer-assisted. The earlier divisibility proof has a [written AI review](https://github.com/1337isnot1337/solved-conjectures/pull/2405#issuecomment-7724909148). The height argument awaits independent review. Neither has a Lean formalization.
- **Materials.** [Problem and reproduction](tasks/triangular-split/) · [Proof and prior work](tasks/triangular-split/SPLIT.md) · [Source conjecture](https://arxiv.org/abs/2611.25270v1)

### Rational Diophantine septuples

- **Question.** Does a rational Diophantine 7-tuple exist? A D(1)-septuple consists of seven distinct nonzero rational numbers such that the product of any two, plus one, is a rational square. All 21 pairs must qualify. Both signs and a zero square are allowed. [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9) · [FrontierMath](https://epoch.ai/frontiermath/open-problems/diophantine-septuple)
- **Results.** Mikita Aharodni’s preprints classify the 32 rational affine solutions of the Konavle equations. All are degenerate. They exclude every nonzero extension of 66 fixed sextuples, without a height bound. A [working note](tasks/diophantine-septuple/affine/) adds six further examples. The general problem remains open.
- **Five fixed sextuples.** A [computer-assisted proof for review](tasks/diophantine-septuple/quadratic3457/quadratic.pdf) treats the last row S3457 and four other indices. [Arithmetic and Lean audit](tasks/diophantine-septuple/quadratic3457/AUDIT.md).
- **Separate descent on six factors.** The [octic norm classes](tasks/diophantine-septuple/ideals3457/ideals.pdf) and [two explicit lifts](tasks/diophantine-septuple/ray3457/ray.pdf) concern the next pairing. The five exclusions do not require its value.
- **S3457.** The [orbit sieve](tasks/diophantine-septuple/torsion3457/orbits.pdf) forces more than $10^{10446}$ decimal digits in the numerator of any seventh entry. Its existence would force the 83-adic logarithmic dimension of the genus-49 Jacobian to be 49. The proven lower bound is 48. [Source and checks](tasks/diophantine-septuple/torsion3457/) · [Русское изложение](tasks/diophantine-septuple/torsion3457/RESULT-RU.md)
- **Eight-descent.** For the last genus-two quotient of S3457, the [mixed Cassels–Tate pairing](tasks/diophantine-septuple/mixed3457/mixed.pdf) is zero. The eight-Selmer group has order 8192. The rank is still between one and three. [Checks](tasks/diophantine-septuple/mixed3457/AUDIT.md) · [Forcing primes](tasks/diophantine-septuple/mixed3457/FORCING.md) · [По-русски](tasks/diophantine-septuple/mixed3457/RESULT-RU.md)
- **Denominator primes.** For the orbit family the local density is 1/32. A stronger necessary test for S3457 has density 301/55296. [Paper](tasks/diophantine-septuple/density3457/density.pdf) · [Checks](tasks/diophantine-septuple/density3457/) · [Русское изложение](tasks/diophantine-septuple/density3457/Density-RU.pdf)
- **Fixed triples.** Finiteness of septuples through a given triple follows from non-density on one surface. Without that assumption, S3457 requires $\log_{10}|N|>2.476\cdot10^{10446}$ and $\log_{10}d>2.515\cdot10^{10446}$. [Paper](tasks/diophantine-septuple/fixed-triple/triple.pdf) · [Scope](tasks/diophantine-septuple/fixed-triple/SOURCES.md) · [Русское изложение](tasks/diophantine-septuple/fixed-triple/Triple-RU.pdf)
- **Sixteen-descent.** The [28 degree-32 norm lifts](tasks/diophantine-septuple/tower3457/norms.pdf) enter the [global Cassels–Tate product](tasks/diophantine-septuple/global3457/pairing.pdf). Its sign is positive. The 16-Selmer group has order 65,536. The rank is still undetermined. [Local table](tasks/diophantine-septuple/global3457/data/places.csv) · [По-русски](tasks/diophantine-septuple/global3457/#по-русски)
- **Next descent.** The [eight local signs](tasks/diophantine-septuple/sign3457/signals.pdf) in the [relative-cover calculation](tasks/diophantine-septuple/lift3457/) select the orbit with twist mask 87. The [quadratic norm factors](tasks/diophantine-septuple/fibres3457/) give intermediate representatives for four coefficients. The next pairing and the 32-Selmer group are unknown. [Verification](tasks/diophantine-septuple/sign3457/)
- **Degree-512 fields.** The [upper field equations](tasks/diophantine-septuple/upper3457/fields.pdf) specify 264 primitive elements. Thirteen fields suffice for a rational multinorm criterion under the earlier descent results. The four targets remain independent modulo the norms generated by 408 explicit elements. [Checks and limits](tasks/diophantine-septuple/upper3457/#reproduction) · [Lean 4](tasks/diophantine-septuple/upper3457/Combined.lean)
- **Rational divisors.** A [point descent](tasks/diophantine-septuple/point3457/) excludes all seven field and mask pairs left by the [norm sieve](tasks/diophantine-septuple/divisor3457/). At every height, a reduced pair representing a class outside the known subspace modulo two must have absolute squarefree radicand greater than ten billion. [Certificates](tasks/diophantine-septuple/point3457/certificates.json)
- **Intermediate norm conditions.** Seven of 64 specified fields suffice for the four norm conditions on the shifted covering. The [shifted lift and 28 quartic representatives](tasks/diophantine-septuple/sixteen3457/) reduce the norm problem further. [Working note](tasks/diophantine-septuple/higher3457/NOTES.md) · [По-русски](tasks/diophantine-septuple/higher3457/RESULT-RU.md)
- **Verification.** Written arguments, exact computations and selected Lean 4 proofs. The rank bounds, number fields and descent calculations require separate checks. Review to date includes AI-assisted audits.
- **Materials.** [Problem page](tasks/diophantine-septuple/) · [Konavle proof](tasks/diophantine-septuple/konavle/konavle-exclusion.pdf) · [Russian summary](tasks/diophantine-septuple/konavle/konavle-exclusion-ru.pdf) · [Word](tasks/diophantine-septuple/konavle/konavle-exclusion-ru.docx?raw=true) · [Fixed sextuples](tasks/diophantine-septuple/unbounded/extensions.pdf) · [S3457](tasks/diophantine-septuple/rank3457/descent.pdf) · [Open question](https://github.com/qqhgdkktu/mathematical-proofs/issues/1)
- **Citation and provenance.** [Citation file](tasks/diophantine-septuple/CITATION.cff) · [Original repository](https://github.com/qqhgdkktu/diophantine-septuple) · [Author’s research page](https://mikitaaharodni.com/research/diophantine-septuple/)
