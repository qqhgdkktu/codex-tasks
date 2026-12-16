# Catalogue history

## 2026-12-16

- Added C11 preprints on the [four-use endpoint](tasks/depolarizing-threshold/reports/four-use-en.pdf) and the [five-use bound and six-use tests](tasks/depolarizing-threshold/reports/five-use-en.pdf), together with [replay instructions](tasks/depolarizing-threshold/BLOCK-AUDIT.md). The quadratic thresholds satisfy q₄ = q₃ ≤ q₅ < 0.221702. The general capacity threshold remains open. The [technical appendices](tasks/depolarizing-threshold/reports/appendices-ru.pdf) and [code](tasks/depolarizing-threshold/audit/appendices/README.md) cover independent triples, sparse five-site inputs and further six-site families. Both papers are computer-assisted preprints for review.

## 2026-12-15

- Added [Shorter Dicke Blocks for the Qubit Depolarizing Channel](tasks/depolarizing-threshold/reports/dicke-blocks-en.pdf) as an unrefereed C11 preprint. At q ≤ 0.2085 a shifted Dicke input suffices for every integer M ≥ 4.2 × 10¹³⁹. The [verification record](tasks/depolarizing-threshold/DICKE-AUDIT.md) separates the fixed-input comparison, new input, two spectral checks and partial Lean formalization. The general threshold remains open.

## 2026-12-14

- Included the [caterpillar construction](tasks/gyarfas-lehel/), [product triples](tasks/diophantine-septuple/affine/) and the two S3457 papers on [torsion](tasks/diophantine-septuple/torsion3457/) and [eight-descent](tasks/diophantine-septuple/mixed3457/) in the published catalogue as work for review. The general questions remain open.

- Added the [eight-descent for S3457](tasks/diophantine-septuple/mixed3457/) to the research branch. The mixed pairing in equation (13) of the earlier four-descent vanishes. The rational rank and the extension problem remain open. The [supplement](tasks/diophantine-septuple/mixed3457/FORCING.md) checks the orbit family rule of Cinna Davis and sharpens the uniform upper bound for the local numerator test.

- Renamed `codex-tasks` to `mathematical-proofs`. The [English bibliography](README.md#english-papers) links each paper to its PDF and LaTeX source. The [CSL-JSON catalogue](papers.json) includes abstracts and direct PDF links.

- Added a [density-one obstruction for triangular pairs](tasks/triangular-split/) to the research branch, with a finite character test and two computations of the small-prime counts. The case of every split parameter remains open here.
- Added [torsion and logarithmic directions for S3457](tasks/diophantine-septuple/torsion3457/) on the research branch, following the [work on product triples](tasks/diophantine-septuple/affine/). This study strengthens the height bound and isolates the remaining direction on a genus-two quotient. It does not exclude S3457.

- Added the [caterpillar construction](tasks/gyarfas-lehel/) to the research branch with a written argument and finite checks. The case of an arbitrary largest tree remains open.
- Imported [rational Diophantine septuples](tasks/diophantine-septuple/) with all 12 commits through [59bbab2](https://github.com/qqhgdkktu/diophantine-septuple/commit/59bbab22958ae0c933cf16f8a082bf19eed4e585). The [initial import](https://github.com/qqhgdkktu/mathematical-proofs/commit/f6a05c5de8e44a9a2529a9ae48f7a4baf307b787) preserves all 732 tracked files, including 20 PDFs and five editable Word files. [Issue 1](https://github.com/qqhgdkktu/mathematical-proofs/issues/1) tracks the unresolved existence question.
- Added the [result catalogue](CONTENTS.md), [verification guide](docs/verification.md), and [publication rules](AGENTS.md).
- Indexed the [SubsetConnectivity preprint](tasks/tree-covers/) and the [three-use quadratic threshold for C11](tasks/depolarizing-threshold/) with their scope and review status.
