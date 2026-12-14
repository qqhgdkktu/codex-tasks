# Independent check of the bounded-degree search on nine vertices

The second implementation in [independent.cpp](independent.cpp) rules out six trees of maximum degree at most five covering all pairs, triples and four-element subsets of nine vertices. Every covering family in [SubsetConnectivity, §5](https://arxiv.org/pdf/2608.19916v2#page=15) must satisfy those three requirements.

## Reproduction

Run these commands from the directory containing the checker and `terminal.txt`. A C++20 compiler with `__uint128_t` support is required. Leave assertions enabled.

```sh
c++ -std=c++20 -O3 -Wall -Wextra -Wpedantic independent.cpp -o independent
./independent terminal.txt
python3 -B terminal.py
```

The C++ checker reads the optional file only after completing its search. It compares all five tree codes of every surviving prefix. The Python script checks the remaining four fields by graph traversal.

## Enumeration

Starting from one vertex, attach a leaf in every possible position. Every tree can be reached this way by reversing a sequence of leaf deletions. Encode a rooted tree by enclosing the sorted encodings of its children in parentheses. Taking the least encoding over possible roots gives a complete invariant for unrooted tree isomorphism. The 47 shapes on nine vertices yield 4,782,969 distinct labelled trees after relabelling and removing duplicates within each orbit. The checker verifies that the four first-tree representatives from the primary search hit each eligible high-scoring orbit exactly once.

The two implementations share the greedy ordering and symmetry argument. At each step, choose a tree covering the most new triples among the remaining members of a hypothetical family. The gains cannot increase. The maximum possible gain is 16. The first and second gains are each at least 14, since there are 84 triples. The last two gains sum to at least 20, so the fifth is at least 10. Consequently the first five trees are distinct. After fixing the first tree, minimize the second tree's edge code under the stabilizer of the first. From the third position onward, break gain ties by smaller edge code.

If two trees leave R triples and the second gain is g, any prospective fifth tree covering h of those R must satisfy R ≤ 2g + 2h. After a third tree of gain z leaves S triples, the corresponding test is S ≤ z + 2h, now measuring h against the three-tree prefix. These tests also hold for earlier candidates. The checker recomputes gains and tie comparisons as the prefix grows.

| Prefix length | Prefixes |
| --- | ---: |
| 2 | 2,468 |
| 3 | 2,299,018 |
| 4 | 62,467,198 |
| 5 | 15,496,670 |

## Last-tree test

Give each edge one unit of weight for each required set containing both endpoints. A spanning tree contributes at most s − 1 edges to a set of size s, with equality precisely when that set induces a connected subgraph. Kruskal's algorithm in descending weight order therefore decides simultaneous feasibility by comparison with the sum of these bounds. Zero-weight edges can always complete the forest.

Exactly eight prefixes permit a sixth tree covering all remaining triples. All eight also permit the remaining pairs and triples together. For each of these prefixes, adding a single uncovered four-element set to the demands makes the target unattainable, even with no degree bound on the sixth tree. This check uses neither leaf elimination nor the supplied fork witnesses.

## Scope of the review

The separate high-degree reduction relies on the eight-vertex obstruction. A rerun of `cover8.cpp --expanded` examined 2,535,754 quadruples and 115,519,425 fixed pairs and found no cover. This was a rerun of the original implementation. It retains the initial symmetry reduction on the sparsest forest. The independent enumeration above covers the bounded-degree branch only.

A separate AI-assisted review of the general argument examined the equivariant filling step, the retractions and join bound, the path and cycle estimates, and the final trace contradiction. No gap was identified. The finite computations do not certify those steps for arbitrary orders.
