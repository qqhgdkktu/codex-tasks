# Packing a largest caterpillar with all smaller paths

**Proposed theorem.** Take a path on at least two vertices. Attach any positive number of leaves to each of its vertices to obtain a tree T of order n. The complete graph Kₙ has an edge partition into T and a path on i vertices for each i from 2 through n−1.

Both the length of the spine and the leaf counts are unrestricted above. In particular the maximum degree may grow linearly with n. This is a partial result for [Gyárfás, Conjecture 3.1, p. 6](https://real.mtak.hu/162708/1/ejc40.pdf#page=6), which indexes trees by **edges**, so our T is his tree with n−1 edges. We use the [zigzag paths and star switches](https://github.com/1337isnot1337/solved-conjectures/blob/1b796164af93a57f7debe5fc83c9f84f56367fde/results/gyarfas-lehel-nested-label-packing/LARGEST-DOUBLE-BROOMS-AND-SPIDERS.md) of [#2330](https://github.com/1337isnot1337/solved-conjectures/pull/2330). The choice that matters here is which child will continue the spine.

## A sufficient condition with gaps

Write the ordered spine as v₁, …, vₛ and the numbers of attached leaves as L₁, …, Lₛ. Allow zeros at interior positions. Both ends still have positive counts. Root T at v₁. For 2 ≤ i ≤ s, let kᵢ count the children of vᵢ. Thus kᵢ = Lᵢ + 1 for i < s and kₛ = Lₛ. In particular kᵢ ≥ 1.

Charge one leaf of the root for each **even** kᵢ such that either i = 2 or the preceding spine vertex has just one child. Write h for the total charge. We prove that **h ≤ L₁ suffices** in either chosen orientation. If all leaf counts are positive, every nonterminal spine vertex has at least two children. Only i = 2 can incur a charge, proving the theorem once the criterion is established.

## Starting partition

Put m = n−1. Use the star centred at 0 on the labels 0, …, m. For each pivot p from 2 to m take the simple path Q(p) starting

> p, p−1, p+1, p−2, p+2, …

and stop just before the first term outside 1, …, m. Its edge in position 2j+1 joins p+j to p−j−1, and its edge in position 2j+2 joins p−j−1 to p+j+1, for j ≥ 0. For any 1 ≤ x < y ≤ m the sum x+y fixes the pivot p = ⌈(x+y)/2⌉. For sum 2p−1 take j = y−p in the first formula. For sum 2p take j = y−p−1 in the second. In both cases j ≥ 0 and all preceding terms lie between x and y, so truncation has not removed the edge. This accounts for every nonstar edge exactly once.

The number of edges of Q(p) is min(2(p−1), 2(m−p)+1). These bounds come from the available labels below and above p respectively. For every even length 2a in 1, …, m−1 take p = a+1, and for every odd length 2a+1 in that range take p = m−a. This realizes all m−1 lengths with the m−1 paths.

## Labelling the spine and its leaves

Give v₁ label 0. Give v₂ label m, treating it as a block of size one. Process v₂ through vₛ in order. At vᵢ write u for its label. All unused labels form an initial interval beginning at 1 whenever it is nonempty.

1. If kᵢ is even and the preceding block containing u is a singleton, reserve the largest unused label as a leaf of 0.
2. Take the kᵢ largest remaining labels as a consecutive block for the children of u. Write b for its minimum.
3. If there is a next spine vertex, give it b when its own child count is odd. For an even next count, give it b+1 if the block has at least two labels, and b otherwise. All other children are leaves.

Assign the leftover labels to the remaining leaves of 0. Exactly h labels were reserved in step 1. There are enough labels at every prefix because m = 1 + L₁ + k₂ + ⋯ + kₛ and h ≤ L₁.

Immediately before step 1 the largest unused label is one below the minimum of the preceding block. Hence the largest child of u has label **u−1 for odd kᵢ** and **u−2 for even kᵢ**. In the even case either u was the second smallest in its block, or the reservation opened the required gap below a singleton.

## Trading the edges

For odd kᵢ first take the single child u−1. It is the only neighbour of the starting vertex u in Q(u). For either parity the remaining children come in pairs

> u−2j, u−2j−1 for 1 ≤ j ≤ ⌊kᵢ/2⌋.

Their edges to u have sums 2(u−j) and 2(u−j)−1. Both therefore belong to Q(u−j), and together they exhaust the two edges there at u. The labels in each pair are positive by construction, so these pivots are in range.

Each group uses a different pivot within the block. Every pivot used here is at least b+1, because its edge joins u > b to a child of label at least b. The next parent is at most b+1 and all its children are at most b−1. Its pivots are at most b. Thus the pivot ranges decrease strictly along the spine.

In each selected original path replace u by 0. Each path is used at most once and originally avoided 0, so its order and simplicity are preserved. For each child x in the corresponding group this removes ux from that path and inserts 0x. Make the opposite exchange in the star. The groups are disjoint as sets of children. A continuing spine vertex can itself receive children after having been transferred, since its incoming edge and its outgoing edges are different. The unexchanged star edges go exactly to v₂ and the L₁ leaves at the root. All other vertices now have precisely their prescribed parent. This proves the criterion.

For instance, (1, 0, 1, 0, 1, 0, 1) costs two root leaves in both orientations. This shows a limit of the criterion only. The argument leaves the case of arbitrary caterpillars open.

## Comparison with previous constructions

Consider the profiles **(2, 2, 2t+1, 2, 2)** for integers t ≥ 5. Their order is n = 2t+14, their diameter is six and their spine degrees are 3, 4, 2t+3, 4, 3.

- These trees have five branching vertices. They lie outside the broom, double broom and spider cases. At least one of the two vertices of degree four is a nonroot in every rooting and has three children. This rules out the even-child hypotheses of [the rooted switches](https://github.com/1337isnot1337/solved-conjectures/blob/1b796164af93a57f7debe5fc83c9f84f56367fde/results/gyarfas-lehel-nested-label-packing/LARGEST-DOUBLE-BROOMS-AND-SPIDERS.md). The last corollary there leaves its donor at a spine end and gives each interior spine vertex an even number of leaves. Here the middle count is odd.
- [Woźniak, §5.3.1, p. 68](https://kmd.agh.edu.pl/home/wms_katedry/kmd/Packing_of_graphs.pdf#page=67) reports Straight's caterpillar case with maximum degree three and further restrictions. The diameter restriction of Hobbs, Bourgeois and Kasiraj allows at most one tree of diameter greater than three, whereas many prescribed paths here exceed it. The [Luong-Le and Isaak abstract](https://doi.org/10.2139/ssrn.6424039) assumes a largest tree of radius at most two.
- The [degree bound of Allen et al.](https://arxiv.org/abs/2106.11720) is cn/log n for sufficiently large n, which misses the tail of this family. [Janzer and Montgomery](https://arxiv.org/abs/2403.10515) pack a linear number of the largest trees. Here every smaller path is prescribed down to order two.

### A limit of the half-complete graph step

[Fishburn](https://doi.org/10.1002/jgt.3190070309) studies a recursion packing the largest tree together with a smaller half-complete graph. [Guichard and Massman, pp. 123–124](https://combinatorialpress.com/article/jcmcc/Volume%2008/vol-008-paper%2018.pdf#page=2) credit Pritikin with characterizing the trees admitting this step. We check the obstruction for the displayed family directly. The comparison concerns only this single step.

On labels 1, …, N let H(N) have edges ij for distinct labels with i+j ≥ N+1. The degree at i is i for 2i ≤ N and i−1 otherwise. Thus the degrees are 1, …, N−1 with ⌊N/2⌋ repeated. Two distinct vertices are adjacent exactly when their degrees sum to at least N. Indeed two labels in the lower half never qualify, two in the upper half always qualify, and for a mixed pair the degree sum is the label sum minus one.

Suppose H(n) splits into the displayed tree T and a residual H(W) with two isolated vertices, where W = n−2. Write d and r for the original and residual degrees at a vertex. Draw an arrow from d−1 to r. Its drop is the degree in T minus one, so only leaves give loops. As multisets, the starts are 0, …, W with an extra ⌊W/2⌋, and the ends are 0, 0, 1, …, W−1 with the same extra entry.

For any integer a from 1 to W, exactly one more start than end is at least a. No arrow goes upwards, so exactly one crosses from at least a to below a. Consequently the nonloops form a single descending chain from W to 0. Its five drops are 2, 3, M, 3, 2 in some order, where M = 2t+2 > 10 and W = M+10.

Before the drop M all residual degrees in the chain are at least M. Those vertices are pairwise adjacent in the residual graph since 2M > W. After the drop M all original degrees are at most 11, so no two of those vertices are adjacent in H(n), since 22 < n. Hence neither group contains a T-edge. Deleting the middle spine vertex from the spine leaves two disjoint edges, so each group contains exactly two vertices.

Write A, B for the first two vertices in chain order and C, D for the last two. Vertex A is universal in H(n) and D is isolated in the residual graph, so AD belongs to T. The matching forces AC to be residual. Thus r(A)+r(C) ≥ W. Consecutive arrows give d(B) = r(A)+1 and d(D) = r(C)+1, whence d(B)+d(D) ≥ W+2 = n. Now BD belongs to H(n) and cannot be residual. This gives D a second neighbour in the matching, a contradiction.

## Audit and scope

The search on 14 December 2026 covered [#2327](https://github.com/1337isnot1337/solved-conjectures/issues/2327), the main and research branches of solved-conjectures, surveys, citation records and recent preprints under tree packing, largest tree with smaller paths, caterpillars, half-complete graphs and [Erdős #743](https://www.erdosproblems.com/743). The [claimed general proof](https://arxiv.org/abs/2410.13840) was withdrawn. The [finite and paired-spider results](https://doi.org/10.5281/zenodo.24765084) and [subdivided-star extensions](https://doi.org/10.5281/zenodo.24766675) have different hypotheses. No earlier statement covering the theorem was located. Access to Fishburn and Luong-Le–Isaak was limited to abstracts and secondary accounts. Priority remains unestablished.

Run `python3 -I -B check_caterpillars.py` from this directory. The [checker](check_caterpillars.py) reconstructs the tree from its spine, checks simple path orders and compares the full multiset of edges with all pairs of labels. It covers 17,690 positive ordered profiles through n = 21. Separately, with interior zeros allowed through n = 16, 13,059 pass the criterion and 3,310 lie outside it in the tested orientation. The samples overlap. To print a packing, append the counts in spine order, for example `2 2 11 2 2`.

OpenAI Codex developed the construction and prepared the proof, literature comparison and code in response to a request for a further case of [#2330](https://github.com/1337isnot1337/solved-conjectures/pull/2330). Written self-audit and finite checks only. No independent review or Lean formalization. Gyárfás's full Conjecture 3.1 and the unrestricted tree packing conjecture remain open.
