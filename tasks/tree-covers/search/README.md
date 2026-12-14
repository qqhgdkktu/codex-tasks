# SubsetConnectivity on nine vertices

**Proposition.** The least number of spanning trees on nine labels that induce a connected subgraph on every nonempty subset in at least one tree is seven. The [general construction](../proof/proof.md) gives the upper bound. This computer-assisted lower bound is independent of the topological argument.

Suppose six trees suffice. Repetitions are allowed. If one tree has a vertex of degree at least six, delete that label everywhere. This leaves at most two edges of the chosen tree. Extend each other forest to a spanning tree on the eight remaining labels, preserving the subsets it connects. The [eight-vertex computation](eight.md) excludes this possibility. Its [source](cover8.cpp) includes a positive control with three additional edges.

It remains to consider six trees of maximum degree at most five. We show that even covering all pairs, triples and four-element subsets is impossible under this condition.

## 1. Ordering the trees

There are 84 triples. A tree with degrees $d_i$ covers $\sum_i\binom{d_i}{2}$ of them, by counting their middle vertices. The numbers $d_i-1$ sum to seven and are at most four. The partition $4+3$ yields the maximum score 16. The only other partition scoring at least 14 is $4+2+1$. The first case gives one unlabelled tree. In the second, the three internal vertices form a path and there are three choices of its middle degree.

Order a putative cover greedily **within that cover**, choosing the tree with the largest number of newly covered triples. If $R$ triples and $s$ trees remain, the next gain is at least $\lceil R/s\rceil$. Gains cannot increase. The first five gains are consequently at least 14, 14, 13, 12 and 10 respectively. For instance, even after four gains of 16 at least 20 triples remain.

The [primary program](nine.cpp) enumerates all $9^7=4{,}782{,}969$ Prüfer words. Exactly 1,731,240 trees have degree at most five and score at least ten. Only these trees are needed for the first five positions.

| Score | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Labelled trees | 846,720 | 635,040 | 52,920 | 141,120 | 52,920 | 0 | 2,520 |

Fix one labelled representative of each of the four possible first shapes. Among the relabellings fixing that first tree, take the least edge code of the second. Both operations preserve gains. For positions three onward, break gain ties by smaller edge code. The first five trees are necessarily distinct because their gains are positive.

## 2. Pruning and independent enumeration

After two choices let $g$ be the second gain and $R$ the number still uncovered. A future candidate currently covering $h$ of those $R$ can gain at most $h$ later. If it is to occupy the third, fourth or fifth position, the respective necessary tests are

$$
R\le 4h,\qquad R\le g+3h,\qquad R\le 2g+2h.
$$

Past choices also bound the candidate's gain, measured at each earlier position. Reapply these tests and the tie rules as the prefix grows. The relaxed test for the last tree permits any degree and ignores further ordering restrictions. Failure of this relaxed test excludes the prefix.

The [second enumeration](../checks/independent.md) generates 47 unlabelled trees by leaf attachment and obtains the labelled trees by permutations. Both implementations use the same ordering and symmetry convention. The counts measure accepted prefixes at each stage of the search. They do not enumerate isomorphism classes of covers.

| Length | Prüfer enumeration | Leaf attachment |
| ---: | ---: | ---: |
| 2 | 2,468 | 2,468 |
| 3 | 2,299,018 | 2,299,018 |
| 4 | 62,467,198 | 62,467,198 |
| 5 | 15,496,670 | 15,496,670 |

## 3. Testing the sixth tree

**Leaf elimination.** For the uncovered triples, maintain their intersections with the remaining labels, ignoring sets of size at most one. A leaf $v$ of any witness tree has a neighbour $w$ belonging to every remaining demand containing $v$. An unconstrained vertex can be deleted as well.

Any eligible pair may be used. In a witness tree delete $v$, keep the component containing $w$, and join the former neighbour of $v$ in each other component directly to $w$. Demands avoiding $v$ remain connected. Those containing $v$ contain $w$ as well, so their traces stay connected after the reconnection. Conversely, attach $v$ as a leaf at $w$ to extend a witness for the traces. With only one vertex left there are no constraints. This proves the test by induction. See also the [earlier study of the eight-leaf case](https://github.com/vltanh/phylogenetics-open-questions/blob/main/answers/packages/kollmann2026.1-cherry-picking-covers/paper.tex).

**Maximum spanning trees.** Give each pair weight equal to the number of demands containing it. Any tree contributes at most $|A|-1$ edges to demand $A$, with equality exactly for an induced connected subgraph. Hence the maximum spanning-tree weight equals $\sum_A (|A|-1)$ precisely when all demands can be met. The primary program implements Prim's algorithm. Compiling with `-DMST_ONLY` uses that test throughout. The independent program uses Kruskal's algorithm.

Exactly eight prefixes permit a sixth tree covering all remaining triples. The same eight allow all remaining pairs and triples together. In each prefix 37 sets are uncovered, comprising 4 pairs, 11 triples, 16 four-sets and 6 five-sets. In particular, we can choose two missed pairs $vx,vy$ and a missed four-set $A$ containing $x,y$ but excluding $v$. To meet these three demands the last tree would have to contain both edges and an internal path in $A$ from $x$ to $y$. That creates a cycle. The other implementation detects an incompatible four-set directly by the weight criterion.

## 4. Certificates and replication

Each line of [terminal.txt](../checks/terminal.txt) has the form `certificate t1 t2 t3 t4 t5 A v x y`. Number vertices from 0 to 8. In a tree code, edge $ij$ with $i<j$ is bit $j(j-1)/2+i$. In the subset code, vertex $i$ is bit $i$. The first line has $A=58$, the set $\{1,3,4,5\}$, and the two pairs are $\{7,3\}$ and $\{7,5\}$.

Run these commands in `tasks/tree-covers` with Python 3.10+ and a C++20 compiler supporting unsigned 128-bit integers. Keep assertions enabled.

```sh
python3 -B checks/terminal.py
sh check.sh search
```

The first command is a short reachability check on the supplied data. It also checks a six-tree control covering 506 of the 511 sets. The second runs both eight-vertex modes, both primary nine-vertex modes and the independent bounded-degree implementation. It compares the terminal records and counts and keeps the logs in `build/`.

[Terminal.lean](../lean/Terminal.lean) checks the eight arithmetic obstructions. Search completeness is supported by the enumeration argument and executable checks. The eight-vertex branch has one implementation with two symmetry settings.
