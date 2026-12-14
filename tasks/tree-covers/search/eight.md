# SubsetConnectivity on eight vertices with a two-edge forest

**Computational result.** Five spanning trees on the same eight labelled vertices, even with one additional forest containing at most two edges, cannot cover all nonempty subsets. Three extra edges suffice.

A graph covers a subset if its **induced** subgraph on that subset is connected. The graph used may depend on the subset. All graphs here are simple and undirected. Isolated vertices in a supplementary forest are allowed. A singleton is always connected.

This is a finite strengthening of the eight-vertex lower bound for the star covering problem in [Kollmann, Murakami and Suzuki, §5 and §7](https://arxiv.org/abs/2608.19916). The [earlier eight-leaf computation](https://github.com/vltanh/phylogenetics-open-questions/tree/main/answers/packages/kollmann2026.1-cherry-picking-covers) treats five trees alone. The centroid reduction and the separate degree cases here build on that approach. The extra forest changes both tests. In particular, after deleting a high-degree vertex, **two** residual forests may help cover the seven remaining vertices. We check whether the deleted vertex can actually be restored.

## Consequence for nine vertices

If six trees cover every nonempty subset of nine vertices, each tree must have maximum degree **at most five**. Suppose a vertex has degree at least six in one tree. Deleting it leaves at most two edges of that tree, since the original tree had eight edges. The other five restrictions are forests. Extend each independently to a spanning tree on the remaining eight vertices by joining components. This preserves all previously connected subsets, contradicting the result above.

The [nine-vertex checker](README.md) handles the remaining case with maximum degree five. The proof for all orders is [separate](../proof/proof.md).

## Reproduce

Use a C++20 compiler supporting the 128-bit unsigned integer type `__uint128_t`, such as Clang or GCC. The checker uses one thread, the standard library and integer bit sets. It requires no network access, random seed, downloaded certificate or solver.

```sh
c++ -std=c++20 -O3 -Wall -Wextra -Wpedantic cover8.cpp -o cover8
./cover8
./cover8 --expanded
```

The default run reports

```text
Controls passed (three edges suffice, deleting 02 loses a pair).
Degree <= 4: 40572 triples of double-stars, 76524 four-tree prefixes, no five trees cover 55 triples.
Degree >= 5: 1559 forests per centroid, 2535754 candidate quadruples, 141988 searched, 7555041 fixed pairs tried.
NO COVER: five spanning trees plus a forest of at most two edges on K8.
```

The expanded run skips the final symmetry reduction on quadruples. It retains the initial choice and relabelling of a sparsest forest. It searches 2,535,754 quadruples and tries 115,519,425 fixed pairs. Counts refer to search branches and may include equivalent labellings. Either run is sufficient to check the obstruction.

Exit code zero and the final `NO COVER` line indicate completion. A discovered cover would be independently checked by reachability on all 255 nonempty subsets and printed with exit code one. Any failed invariant or interrupted run is inconclusive.

## Why the search is exhaustive

In any forest an induced nonempty set of size s is connected exactly when it contains s−1 edges. We use this equality for all search masks. A forest of at most two edges can connect at most one triple and no subset of size four or larger. We may pad the extra forest to two distinct edges, since any two distinct edges form a forest and adding an edge preserves connectivity.

### Case I. Maximum degree at most four

A tree covers exactly the sum of binomial(d,2) over its vertex degrees d, by counting the middle vertex of each three-vertex path. The eight nonnegative degree excesses d−1 sum to six. If all degrees are at most four, the largest triple count is 12, attained only by excesses 3,3 and six zeros. These are double-stars with adjacent degree-four centres. Every other shape covers at most ten triples, with the next best excesses 3,2,1. The checker generates all 8⁶ Prüfer words and groups the eligible trees by their triple counts.

The five trees must cover at least 55 of 56 triples. With only two double-stars the sum is at most 54. Repeated trees also cannot reach 55. All 560 labelled double-stars are isomorphic, so relabel a chosen one as the first entry. Enumerate two more in increasing index order. Order the last two trees by decreasing triple count and, within each count, increasing index. The fourth must cover either 12 or 10 triples, since 3·12 + 2·9 = 54. At each step discard prefixes whose current union plus the maximum possible further contribution is too small. No five-tree union reaches 55.

### Case II. Some vertex has degree at least five

Relabel that vertex as 7 and delete it. Its tree H leaves a forest of at most two edges on vertices 0 through 6. The supplementary forest W also leaves at most two. The four remaining forests must therefore cover every set of size at least four on those seven vertices.

**Centroids.** For the argument only, extend each of the four forests to a seven-vertex tree. Every tree on seven vertices has a centroid whose removal leaves components of size at most three. To find one, move into any adjacent component of size at least four. The component left behind has size at most three and the next oversized component, if any, is strictly smaller. Every connected subset of size at least four in the original forest contains that tree's centroid. The four chosen centroids are distinct, since otherwise four vertices avoiding them could be selected. Relabel the centroids 0,1,2,3 and let the other vertices be 4,5,6. The set {i,4,5,6} must be connected in forest i alone.

**Enumeration on seven vertices.** The checker enumerates all masks of the 21 possible edges, retaining acyclic masks of three to six edges. For position i it requires that {i,4,5,6} be connected and that every connected set of size at least four contain i. There are 1,559 choices per position. A large subset containing just two centroids must be covered by one of their forests, which gives a pairwise compatibility filter. We also check the full union of all 64 large subsets. Discard a quadruple if it misses more than four pairs or two triples. For each missing triple one of the residual forests must spend both edges within it. Any missing pairs outside those triples must fit into the remaining budget.

**Symmetry.** Put a sparsest forest in position zero and choose its least edge mask under permutations fixing 0 and preserving the two vertex classes. In the default run also minimize the entire tuple lexicographically under all 4!·3! permutations of the two classes, moving each forest with its centroid. Each entry is ordered first by edge count and then by edge mask. The globally least tuple always satisfies the first reduction.

**Restoring vertex 7.** A forest on seven vertices lifts to a tree on eight by joining 7 to exactly one vertex of each component. Fewer would disconnect the result, and more would create a cycle. Enumerate every such choice, both for the four ordinary forests and for each of the 232 possible residues of H. Enumerate all choices of two edges for W on eight vertices. A fixed pair (H,W) is eligible when it supplies all pairs and triples still missing on seven vertices. We cache these options by the missing sets. For a fixed H we may discard an eligible W if another eligible W covers a superset of the remaining rows together with H.

There are 127 sets containing 7 and at least one other vertex. For the sets still uncovered by H and W, choose the first uncovered set. Every completion must cover it with a lift of some unused ordinary forest. Branch over every such forest and lift, remove that forest from consideration and subtract the covered sets. At depth at most four this decides the remaining constraints. No branch succeeds.

## Sharpness and controls

On vertices 0,1,2,3 use the complementary paths 0–1–2–3 and 2–0–3–1. They cover all subsets of these four vertices. Extend the first path to a spanning tree by attaching 4,5,6,7 as leaves of 0. Take the four full stars centred at 4,5,6,7 as the other four trees. Any subset containing one of these four vertices is covered by its star. Keep the second path as the three-edge forest.

The checker verifies this positive control by graph traversal, then deletes edge 0–2 from the supplementary path and verifies that the modified family fails. These controls check the connectivity convention. The exhaustive argument above establishes impossibility for every family with two supplementary edges.

This is a computer-assisted finite argument. The checker has no formal proof in a theorem prover.
