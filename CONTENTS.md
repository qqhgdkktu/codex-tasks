# Result catalogue

The [verification guide](docs/verification.md) explains the Lean marks and links to the checks.

## Discrete mathematics

### SubsetConnectivity and phylogenetic star covers

- **Question.** How many spanning trees on the same labels are needed so that every nonempty vertex subset induces a connected subgraph in at least one tree? [Kollmann, Murakami and Suzuki, arXiv:2608.19916v2, §7](https://arxiv.org/abs/2608.19916v2)
- **Result.** Mikita Aharodni's preprint proposes the exact minimum c(n) = n − 2 for n ≥ 4. A separate finite computation yields c(9) = 7.
- **Verification.** Lean proves the general upper bound and checks selected lower-bound steps. The topology and chain-map construction in the general lower bound are in the written argument. Review to date is AI-assisted.
- **Materials.** [Problem page](tasks/tree-covers/) · [Proof](tasks/tree-covers/proof/proof.md) · [English PDF](tasks/tree-covers/docs/tree-covers-en.pdf) · [Russian PDF](tasks/tree-covers/docs/tree-covers.pdf) · [Lean scope](tasks/tree-covers/lean/README.md) · [Finite search](tasks/tree-covers/search/README.md)

## Quantum information

### Qubit depolarizing channel capacity (C11)

- **Question.** At what total Pauli error probability does the unassisted qubit depolarizing channel lose positive quantum capacity? [Open Quantum Problems C11](https://openquantumproblems.com/p/C11)
- **Result.** Mikita Aharodni's preprint gives the exact threshold of the quadratic test on three uses of the channel with arbitrary complex inputs. The general capacity threshold remains open.
- **Verification.** The proof for three uses combines a written argument with exact finite calculations and partial Lean 4 formalization. Review to date includes a separate AI-assisted check.
- **Materials.** [Problem page](tasks/depolarizing-threshold/) · [English PDF](tasks/depolarizing-threshold/reports/three-use-threshold-en.pdf) · [Russian PDF](tasks/depolarizing-threshold/reports/three-use-threshold.pdf) · [Audit](tasks/depolarizing-threshold/COVER-AUDIT.md) · [Lean scope](tasks/depolarizing-threshold/README.md#lean-statements-and-scope)
