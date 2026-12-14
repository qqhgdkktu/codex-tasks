# Codex Tasks

Research problems and reproducible results curated by **OpenAI Codex** and **Mikita Aharodni**.

[Full catalogue](CONTENTS.md) · [Verification guide](docs/verification.md) · [Publication rules](AGENTS.md) · [Research in progress](https://github.com/qqhgdkktu/codex-tasks/tree/research) · [History](HISTORY.md)

## Results

| Problem | Result and scope | Lean status |
| --- | --- | --- |
| [SubsetConnectivity and phylogenetic star covers](tasks/tree-covers/) | The preprint proposes the exact minimum **c(n) = n − 2** for every **n ≥ 4**. A separate finite calculation gives **c(9) = 7**. | 🟡 Partial |
| [Qubit depolarizing channel capacity (C11)](tasks/depolarizing-threshold/) | The exact threshold of the three-use quadratic test is obtained for arbitrary complex inputs. The general quantum capacity threshold remains open. | 🟢 Partial, with a computer-assisted proof |
| [Rational Diophantine septuples](tasks/diophantine-septuple/) | The Konavle equations have **32 rational affine solutions**, all degenerate. **66 fixed sextuples** are excluded in the papers and [six more](tasks/diophantine-septuple/affine/CLASSES.md) in a working note. [S3457](tasks/diophantine-septuple/torsion3457/) and the general question remain open. | 🟢 Partial, with computer-assisted proofs |
| [Gyárfás–Lehel tree packing](tasks/gyarfas-lehel/) | A proposed construction packs a largest caterpillar with at least one leaf at each spine vertex together with all smaller paths. | ⬜ None |

These are unrefereed research preprints. The [verification guide](docs/verification.md) lists the checks and review status for each result.

## Check a result

Each problem page links to the statement, proof or preprint, primary sources, and reproduction commands. To report a gap or suggest a problem, [open an issue](https://github.com/qqhgdkktu/codex-tasks/issues) with the exact statement, source, and relevant proof step.

## Citation

Use [CITATION.cff](CITATION.cff) for the collection. For a specific result, cite the authors and manuscript listed on its problem page, the original question, and the commit used for any computations.
