# SubsetConnectivity and the covering number of a phylogenetic star

**Mikita Aharodni** · Research preprint · 12 December 2026

[English PDF](docs/tree-covers-en.pdf) · [LaTeX](docs/tree-covers-en.tex) · [Read online](proof/proof.md) · [Препринт на русском, PDF](docs/tree-covers.pdf) · [Word](docs/tree-covers.docx) · [Русский текст с проверками](proof/ru/README.md) · [Lean 4](lean/README.md) · [Finite search](search/README.md)

**How many spanning trees on the same n labels suffice to connect every vertex subset?** The preprint proposes the exact minimum **c(n) = n − 2 for every n ≥ 4**. Equivalently, this is the ordinary covering number for shortest cherry-picking sequences on a rooted phylogenetic star with n leaves.

A tree covers a nonempty set $A$ when the induced graph $T[A]$ is connected. Each set may use a different tree. Paths must stay inside the set. In the phylogenetic formulation the surviving leaf may depend on the restriction.

**Status, 12 December 2026.** This is a proposed proof, made available for scrutiny. The general upper bound and selected lower-bound steps have been checked in Lean 4. The general lower bound is a mathematical argument with a separate finite check at n = 9. The work was prepared and reviewed with AI assistance, including independent review sessions. It has not undergone external peer review.

## The question and the construction

Kollmann, Murakami and Suzuki ask for the star covering number in [§7, p. 20 of arXiv:2608.19916v2](https://arxiv.org/pdf/2608.19916v2#page=20). [Theorem 5.1](https://arxiv.org/pdf/2608.19916v2#page=15) relates it to SubsetConnectivity. Their empty-set convention leaves the same minimum. This project concerns shortest sequences for stars. Other phylogenetic trees and prescribed survivors can give different problems.

![Two complementary paths on four labels. Their edges partition the six pairs, and consecutive triples cover all four three-element subsets.](docs/figures/paths-en.png)

*Figure 1.* On four labels these two paths cover all 15 nonempty subsets. For each additional label, attach it as a leaf to every old tree and include a new star centred at the added label. The old connections persist, and every set containing the new label is connected in the star.

## Lower bound

Suppose a cover has n − 3 trees. Their geometric product is a contractible cubical complex. The [proof](proof/proof.md) constructs two augmentation-preserving chain maps over the rationals. The first takes each cube into a complex of pairwise intersecting admissible sets. Symmetry and a homology bound for a join of smaller complexes supply the required fillings. The second map uses the Helly property of subtrees to return to the product.

The composite has zero diagonal in each cellular basis, hence alternating trace zero. Contractibility and preservation of the augmentation force the alternating trace to be one. The example of a three-vertex path and two disjoint edges in the manuscript explains why the symmetry argument is essential.

## Verification and reproducibility

| Question | Evidence | Limitation |
| --- | --- | --- |
| Can n − 2 trees be constructed for every n ≥ 4? | [Upper.lean](lean/Upper.lean) proves this directly, including acyclicity, pairwise distinctness and induced connectivity. | Gives the upper bound. |
| Which steps of the lower bound are formal? | [Lean statements and hypotheses](lean/README.md) cover counting, combinatorial implications and the trace argument. | The topology and the construction of the chain maps remain outside Lean. |
| Do the small graph calculations agree? | [verify.py](proof/ru/verify.py) and [audit.py](proof/ru/audit.py) check 204 graph types, 247 graph/parameter pairs, 648 blocks and 691,374 coordinate multisets within the [stated ranges](proof/ru/README.md). | The audit shares graph data and checks counts separately by Burnside's lemma. |
| Is c(9) = 7 obtained without the topology? | [Eight-vertex obstruction](search/eight.md), [nine-vertex enumeration](search/README.md) and [second implementation](checks/independent.md). Both bounded-degree searches retain the same eight prefixes among 15,496,670. | The searches share the ordering argument. [Lean](lean/Terminal.lean) verifies the eight final obstructions only. |

From the root of `mathematical-proofs`, run `sh tasks/tree-covers/check.sh python` to check the computations against the manuscript. This requires only Python 3.10 or later and its standard library.

To run the checks individually, change to `tasks/tree-covers` first. All commands below assume this directory. Keep both scripts together with the [original Russian manuscript and its numerical transcripts](proof/ru/RESULT.md). The [reading edition](proof/ru/README.md) uses equivalent TeX notation for GitHub.

```sh
python3 -B proof/ru/verify.py
python3 -B proof/ru/audit.py
python3 -B checks/terminal.py
```

For the full local replication, use Lean 4.36.0 and Clang or GCC with C++20 and unsigned 128-bit arithmetic. Keep assertions enabled. [check.sh](check.sh) builds in `build/`, compares output against the manuscript and checks the certificates against the Lean inputs.

```sh
sh check.sh python
sh check.sh lean
sh check.sh search
```

The English paper can be rebuilt with `cd docs && tectonic tree-covers-en.tex` using [the supplied figure](docs/figures/paths-en.png).

Running `sh check.sh all` performs all three verification steps. The search is the longest. No external solver or network service is needed once the toolchains are available.

## Citation

Mikita Aharodni. *The Minimum Number of Trees Covering Every Vertex Subset*. Preprint, 12 December 2026. [Manuscript](docs/tree-covers-en.pdf) · [Citation metadata](CITATION.cff).

The preprints cite the original `tree-covers` repository. The [original release files and history](https://github.com/qqhgdkktu/mathematical-proofs/tree/7133081f88c96f85757e508054701c98d58aec85) are preserved here. Use [tasks/tree-covers](https://github.com/qqhgdkktu/mathematical-proofs/tree/main/tasks/tree-covers) for the current version.

## References

1. B. Kollmann, Y. Murakami and T. Suzuki. [How many cherry-picking sequences are needed to reduce all subtrees of a phylogenetic tree?](https://arxiv.org/abs/2608.19916v2) 2026. See §§5 and 7.
2. [Covering induced phylogenies by shortest cherry-picking sequences](https://github.com/vltanh/phylogenetics-open-questions/blob/main/answers/packages/kollmann2026.1-cherry-picking-covers/paper.tex). Research note, package kollmann2026.1. The computation on eight leaves motivates the stronger auxiliary problem with a two-edge forest.
3. J. A. Barmak. [Star clusters in independence complexes of graphs](https://arxiv.org/abs/1007.0418). *Advances in Mathematics* 241 (2013), 33–57. See §3.
4. A. Hatcher. [Algebraic Topology](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf). Cambridge University Press, 2002. See §§2.1, 2.2 and 2.C.

## О покрытии всех подмножеств вершин деревьями

В [русском препринте](docs/tree-covers.pdf) предложено доказательство того, что для любого n ≥ 4 достаточно и необходимо ровно n − 2 деревьев. Каждое непустое подмножество должно порождать связный подграф хотя бы в одном дереве. Для девяти вершин получен отдельный вычислительный результат c(9) = 7.

[Редактируемый Word](docs/tree-covers.docx) содержит формулы, четыре рисунка и ссылки на литературу. В [подробной версии](proof/ru/README.md) приведены общее доказательство и протоколы проверок. Формализация нижней оценки в Lean частичная. Внешнего научного рецензирования пока не было.

Из корня `mathematical-proofs` запустите `sh tasks/tree-covers/check.sh python`. Команда выполнит оба скрипта проверки и сверит результаты с разделом 6 доказательства.
