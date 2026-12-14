# The minimum number of trees covering every vertex subset

**Mikita Aharodni** · 12 December 2026

**A proposed proof of the SubsetConnectivity formula for all orders.** This is a research manuscript for independent scrutiny. The proof uses rational chains. The finite computations in this repository are independent checks. The Lean files formalize selected arguments, with the remaining dependencies listed [separately](../lean/README.md).

## 1. Statement

Let $V$ be a set of $n$ labels. A tree $T$ on $V$ covers $A\ne\varnothing$ if its induced graph $T[A]$ is connected. In particular, paths through vertices outside $A$ do not count. Let $c(n)$ denote the least size of a family covering every nonempty $A\subseteq V$.

**Theorem.** For every $n\ge4$ we have $c(n)=n-2$.

The question was posed by [Kollmann, Murakami and Suzuki, §7](https://arxiv.org/pdf/2608.19916v2#page=20). Their Theorem 5.1 identifies this number with the ordinary covering number for shortest cherry-picking sequences on a rooted phylogenetic star. Their paper reports orders 4 through 7. A [separate research note on eight leaves](https://github.com/vltanh/phylogenetics-open-questions/blob/main/answers/packages/kollmann2026.1-cherry-picking-covers/paper.tex) gives a computational treatment of order 8. We do not use those lower bounds.

**Convention and equivalence.** Section 5 of the original paper quantifies over all subsets ([p. 15](https://arxiv.org/pdf/2608.19916v2#page=15)) and counts the empty set as connected in every tree in the proof of Theorem 5.2 ([p. 17](https://arxiv.org/pdf/2608.19916v2#page=17)). Removing that requirement leaves the same minimum.

On the full star, direct an edge from $x$ to $y$ for each step $(x,y)$ of a shortest sequence, which deletes $x$ and retains $y$. Deletion times increase along these arrows, with time $+\infty$ for the final survivor. Thus every label leads to that survivor and the $n-1$ edges form a tree $T$. On restriction to a nonempty label set $A$, exactly the pairs with both endpoints in $A$ act. Neither endpoint has appeared as a first entry at an earlier step, so both are still present. The number of survivors is $|A|-|E(T[A])|$, the number of components of the induced forest. It is one precisely when $T[A]$ is connected. Conversely, successively recording a leaf of a tree and its neighbour and deleting that leaf yields a shortest sequence. This is the ordinary cover problem, where the surviving label can depend on the restriction.

**Upper bound.** The paths $1,2,3,4$ and $3,1,4,2$ partition the six pairs into their edge sets. Their consecutive triples give all four triples. Both cover the full set and every singleton. Upon adding a label, attach it as a leaf to each previous tree and add a star centred on it. Old subsets keep their witnesses and every new subset is covered by the star. This gives $n-2$ trees.

**Lower bound strategy.** Put $m=n-3$. If at most $m$ trees suffice, repeat trees if necessary to obtain $T_1,\ldots,T_m$. Let $Q=\prod_i T_i$ be their geometric product with its cubical cell structure. We will construct an augmentation-preserving chain endomorphism of $Q$ with zero diagonal in every degree. The alternating trace will be both zero and one.

Throughout, a graph used as a complex has no filled triangles. All complexes are finite. We use cubical cellular chains and simplicial chains over $\mathbb Q$. An augmentation sends each vertex to $1$. A chain map preserving it sends each vertex to a linear combination whose coefficients sum to one. Standard background is in [Hatcher, *Algebraic Topology*, §§2.1–2.2 and 2.C](https://pi.math.cornell.edu/~hatcher/AT/AT.pdf).

## 2. A carrier on a product of complete graphs

Work first on $P=(K_V)^m$, so all label and coordinate permutations are available. The subcomplex $Q$ will only be used later. Each cell $C$ of dimension $k$ has $k$ edge coordinates and $m-k$ vertex coordinates. Call the labels occurring as vertex coordinates occupied. Let $S$ be the other labels. Form the simple graph $G_C$ on $S$ of the edge coordinates with both endpoints in $S$, ignoring multiplicity. Thus

$$
|S|\ge n-(m-k)=k+3,\qquad |E(G_C)|\le k .
$$

Call a nonempty set admissible if it contains no occupied vertex and never contains both ends of an edge coordinate. These are precisely the nonempty independent sets of $G_C$. A set admissible for a face is admissible for the cell, since a fixed endpoint excluded at the face prevents inclusion of the entire edge.

Write $N(G)$ for the flag complex whose vertices are the nonempty independent sets of $G$ and whose simplices are pairwise intersecting families of such sets. Write $N_{\ast}$ for this construction on the edgeless graph on $V$. Put $N_C=N(G_C)\subseteq N_{\ast}$.

**Carrier lemma.** There is an augmentation-preserving chain map

$$
F:C_{\ast}^{\rm cub}(P)\longrightarrow C_{\ast}^{\rm simp}(N_{\ast}),
\qquad F(C)\in C_{\ast}^{\rm simp}(N_C)
$$

equivariant for $\mathfrak S_V\times\mathfrak S_m$. The first factor relabels every coordinate simultaneously. The second permutes coordinates and acts trivially on the target.

**Inductive construction.** In dimension zero take the target vertex $S$, which is nonempty and independent. Suppose the map has been constructed equivariantly through degree $k-1$. On an oriented $k$-cell $C$ with $k\ge1$, the chain $z=F(\partial C)$ is a reduced cycle in $N_C$. This uses the face inclusion above and, when $k=1$, the augmentation.

It is enough to show $[z]=0$ in $\widetilde H_{k-1}(N_C)$. Indeed, take one representative per orbit of cells, choose $\partial y=z$ and let $H$ be the stabilizer of the unoriented cell. Write $gC=\varepsilon(g)C$ for its orientation character. Replace $y$ by

$$
\frac1{|H|}\sum_{g\in H}\varepsilon(g)\,g y .
$$

This chain still has boundary $z$, since $gz=\varepsilon(g)z$. It transforms by the orientation character, so transport to the whole orbit is well-defined. We establish the required vanishing in §§2–4.

**Two symmetries.** The following cases only require the vanishing of one class.

1. If two edge coordinates coincide, interchanging them reverses the orientation of the cell and acts trivially on $N_C$.
2. Suppose two leaves of $G_C$ share a neighbour and neither is incident to an edge coordinate meeting an occupied label. After the first case, swap the leaf labels and simultaneously interchange the two corresponding coordinates. This fixes the cell setwise and reverses its orientation, as seen by orienting both edges away from their common neighbour. It acts trivially on homology. Indeed, the subcomplex on **maximal** independent sets includes by a homotopy equivalence. To see this, enlarge each independent set to a chosen maximal one, fixing maximal sets. This is a simplicial retraction. The vertices of any simplex together with their enlargements form a simplex, giving a straight-line homotopy of the composite to the identity. Each maximal independent set contains both leaves or neither, so the permutation fixes this subcomplex pointwise.

In both cases $[z]=-[z]$, hence $[z]=0$ over $\mathbb Q$. The second argument does not require the chosen retraction to be equivariant.

For the rest of the proof of the lemma neither case occurs. Write $G=G_C$. Let $b$ count edge coordinates meeting at least one occupied label. Thus $k=|E(G)|+b$. In any group of leaves with a common neighbour, all but at most one touch such a coordinate. A single such coordinate touches at most one free leaf.

## 3. Decomposition into opposite blocks

An isolated vertex belongs to every maximal independent set, making their complex a simplex. We may therefore assume there are no isolates. There is a leaf since $|E(G)|\le |S|-3$. In each component consisting of a single edge designate one endpoint as a leaf and the other as its support. In every larger component take all degree-one vertices as leaves and their neighbours as supports. The sets of leaves $L$ and supports $R$ are disjoint. With $r=|R|$ we have

$$
\ell=|L|=r+d,\qquad 0\le d\le b .
$$

If two supports are adjacent, extend all leaves together to a maximal independent set. A disjoint maximal independent set would have to contain every support, since otherwise it could add one of its leaves. This is impossible. The chosen vertex of the maximal-set complex consequently forms a cone apex.

Assume $R$ is independent. Put $J=S\setminus(L\cup R)$ and let $U$ be the graph induced by those vertices of $J$ with no neighbour in $R$. At each support a maximal independent set contains either the support or all its leaves. Every one of the $2^r$ patterns occurs, by extending its prescribed independent set.

Patterns that are not opposite agree somewhere, so their sets intersect. Because the complex is flag, the maximal-set complex is a join of $2^{r-1}$ blocks indexed by opposite pairs of patterns. Each side of a block is a simplex. Sets on opposite sides can intersect only in $U$, since a vertex of $J$ adjacent to a support is forbidden on one side.

If $U$ is empty, the block consists of two disjoint simplices. Otherwise each maximal independent set of $U$ is realized as a trace on either side. Append that set to the prescribed choices and extend maximally in $G$. No further vertex of $U$ can enter. On a given side replace every trace by a maximal enlargement, keeping one representative per maximal trace fixed. Any cross-intersection survives, and intersections within a side are automatic. The same straight-line homotopy as above justifies this reduction even for empty traces.

Let $a$ be the greatest integer at most $n$ such that every list of at most $a$ maximal independent sets of $U$ can be met by a single independent set of $U$. Set $a=0$ if $U$ is empty. Otherwise $a\ge1$.

**Block lemma.** We have

$$
\widetilde H_i(N(G))=0\qquad\text{for } i<2^{r-1}(a+1)-1 .
$$

For nonempty $U$, cover a block by the left simplex and the union of the closed stars of all right vertices. The latter is acyclic. Every nonempty family of these stars intersects in the closed star of the corresponding right simplex, by the flag property. These intersections are cones, so induction by Mayer–Vietoris gives the assertion. This is also the star cluster argument of [Barmak, §3](https://arxiv.org/pdf/1007.0418#page=5).

The intersection with the left simplex contains its entire $(a-1)$-skeleton. Indeed, any at most $a$ left traces have a common independent transversal in the stated hitting sense, which can be enlarged to a maximal one on the right. Every reduced cycle of dimension at most $a-2$ therefore bounds in the intersection, by filling it in the simplex. For $a=1$ the intersection is nonempty. Mayer–Vietoris gives vanishing of reduced homology of the block below degree $a$. For empty $U$ this follows directly from the two nonempty simplices.

In a join, augmented simplicial chains are the tensor product of the augmented chain complexes shifted up by one degree. Order the vertices of the first factor before the second to get the boundary rule. Over a field one can split each complex into homology with zero differential and contractible two-term summands. Thus the first possible reduced homology degrees add, with an additional one per join. Applying this to the blocks proves the lemma.

## 4. The dimension estimate

It suffices to show

$$
k+1\le 2^{r-1}(a+1). \qquad (1)
$$

Every maximal independent set dominates its graph. This gives two local rules for meeting a list of such sets in $U$.

**Paths.** An induced path on $p$ vertices whose internal vertices have degree two in $U$ can meet $\lfloor(p+1)/4\rfloor$ assigned sets. Assign one set to each triple of positions $1,2,3$ then $5,6,7$ and so forth. It meets the triple by domination of its middle vertex. The selected representatives are independent.

**Cycles.** A cycle component of length $p$ can meet $h=\lceil p/4\rceil$ sets. For $h=1$ this is immediate. Otherwise select a vertex of the first set on that cycle. Deleting its closed neighbourhood leaves $p-3$ consecutive vertices, enough by the path rule if $p\ge4h-2$.

In the last case $p=4h-3\ge5$, representatives of the first two sets can be chosen at distance zero or two. If not, for every $x$ of the first set on the cycle, the second omits $x,x+2$. To dominate $x+1$ it must contain $x+1$. Thus the first omits $x+3$, and it omits $x+1$ by independence. To dominate $x+2$ it must contain $x+2$. On an odd cycle, iterating this step forces every vertex into the first set, a contradiction. Removing the chosen vertices and their neighbours leaves at least $p-5=4(h-2)$ consecutive vertices for the other sets. Both rules can be added over pieces with no edges between them, by assigning disjoint portions of the list. Repeated entries cause no difficulty.

**Counting.** Write $j=|J|$, let $t$ count edges between $R$ and $J$, and $e$ edges inside $J$. Then

$$
k=\ell+t+e+b,\qquad k+3\le\ell+r+j .
$$

Put $\sigma=r-3-b$. We have $t+e\le j+\sigma$. Since vertices of $J$ have degree at least two,

$$
0\le B=\sum_{v\in J}(\deg_G(v)-2)=2e+t-2j\le2\sigma-t. \qquad (2)
$$

In particular $r\ge3+b$. Mark those vertices of $J$ of degree at least three in $G$ or adjacent to $R$. Their number $z$ is at most $B+t\le2\sigma$. The unmarked vertices belong to $U$ and have degree two in $G$. Their induced subgraph consists of cycles and paths, including isolated vertices as paths. Each path sends exactly two edges to marked vertices. At least $t$ incidences of marked vertices go to supports. Hence the number $p_0$ of paths satisfies

$$
2p_0\le2z+B-t\le6\sigma-2t.
$$

The paths have internal degree two in $U$ and the cycles are whole components of $U$. Using the rules and $p\le4\lfloor(p+1)/4\rfloor+2$ on paths gives

$$
j\le z+4a+2p_0\le8\sigma+4a-2t.
$$

The number of list positions used is at most the number of unmarked vertices, so the cap $a\le n$ is harmless. Substituting $\ell=r+d$ and $d\le b$ gives

$$
k+1\le j+2r+d-2\le4a+10r-26-7b-2t. \qquad (3)
$$

**Closing the cases.**

* If $U$ is empty, $j\le t\le2\sigma$. Hence $k+1\le4r-8-b\le2^{r-1}$ for $r\ge3$. The weaker bound $4r-8\le 2^{r-1}$ is an equality at 3 and 4 and persists by induction.
* For $U$ nonempty, $a\ge1$. At $r=3$ use (3) directly. For $r\ge5$ one has $4a+10r-26\le2^{r-1}(a+1)$, starting at $(r,a)=(5,1)$ and increasing either variable.
* At $r=4$, (3) suffices if $a\ge2$ or $b+t\ge1$.
* Otherwise $r=4$, $a=1$ and $b=t=0$. Now $U=G[J]$ and $B\le2$. If $j\ge9$, each maximal independent set $X$ of $U$ has at least three vertices, since domination gives $j\le3|X|+B$. A pair that cannot be met simultaneously must be disjoint with every cross-edge present. Otherwise one common vertex or two nonadjacent ones would suffice. This forces a $K_{3,3}$ and $B\ge6$, a contradiction. So $j\le8$, whence $k+1\le j+6\le14<16$.

This proves (1). The block lemma gives zero reduced homology in degree $k-1$ in every remaining case. The induction constructing $F$ is complete.

## 5. Return map and trace

For each nonempty $A$ choose one witnessing index $i(A)$ from the alleged cover. Define the cubical cylinder

$$
Z_A=\{q\in Q:q_{i(A)}\in |T_{i(A)}[A]|\}.
$$

For a nonempty simplex $\tau$ of $N_{\ast}$ let $Z(\tau)=\bigcup_{A\in\tau}Z_A$. These cylinders have a common point. In each coordinate the imposed subtrees are pairwise intersecting. Root the tree. For each subtree take its nearest vertex to the root, and choose a deepest such vertex $x$. For any other subtree, take a vertex in its intersection with the subtree giving $x$. Both nearest vertices lie on the path from the root to this intersection, in depth order. Thus $x$ belongs to the other subtree too. Unconstrained coordinates are arbitrary.

Contract $Q$ coordinatewise to the common point along unique paths, moving a fraction $s$ of each distance at time $s$. This is continuous in the path metric of a tree and preserves every cylinder. Consequently the union $Z(\tau)$ is contractible. Define an augmentation-preserving chain map

$$
D:C_{\ast}^{\rm simp}(N_{\ast})\longrightarrow C_{\ast}^{\rm cub}(Q),\qquad
D(\tau)\in C_{\ast}^{\rm cub}(Z(\tau)).
$$

At a vertex $A$ take a vertex of $Z_A$. Inductively the image of the boundary is a reduced cycle in $Z(\tau)$, because the carrier of a face is contained in the carrier of the simplex. Fill it by a cubical chain there, using contractibility and cellular homology.

Consider $E=D\circ F\vert_{C_{\ast}^{\rm cub}(Q)}$. For a cell $C$ and a simplex $\tau$ occurring in $F(C)$, every $A\in\tau$ is admissible. If coordinate $i(A)$ is a vertex of $C$, it lies outside $A$. If it is an edge, at least one endpoint is absent, so its open edge does not meet the induced subtree. Thus the relative interior of $C$ misses every $Z_A$ in the union. The cell cannot occur in $D(\tau)$.

Every diagonal entry of $E$ in the cellular bases is zero. Its alternating trace is therefore zero. For any endomorphism of a finite chain complex this alternating trace equals the alternating trace on homology. Indeed, filter each chain group by boundaries and cycles. The trace on boundaries cancels the trace on the quotient by cycles one degree higher, via the differential. But $Q$ is nonempty and contractible. The only ordinary homology is $H_0(Q;\mathbb Q)=\mathbb Q$, on which the augmentation-preserving map acts as the identity. The same alternating trace is one. This contradiction proves the lower bound and hence the theorem.

## Why the symmetry step matters

For $k=4$ and seven free vertices take $P_3\sqcup K_2\sqcup K_2$. There are eight maximal independent sets, each disjoint from exactly its opposite. Their complex is the join of four copies of $S^0$, hence a 3-sphere. Blanket vanishing in degree $k-1$ would fail. Swapping the two leaves of $P_3$ instead kills the specific boundary class needed for the induction.
