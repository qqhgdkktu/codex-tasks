# Packing a caterpillar with all smaller paths

[Written argument](CATERPILLARS.md) · [Construction](check_caterpillars.py) · [Second implementation](audit.cpp) · [Upstream discussion](https://github.com/1337isnot1337/solved-conjectures/issues/2327)

**Research preprint, 14 December 2026.** This is a proposed partial result for [Gyárfás’s Conjecture 3.1, p. 6](https://real.mtak.hu/162708/1/ejc40.pdf#page=6). No independent mathematical review, Lean formalization or priority claim.

## Statement

Take a path on at least two vertices and attach one or more leaves to each vertex. Write T for the resulting tree and n for its number of vertices. The proposed construction partitions the edges of Kₙ into T and one simple path on i vertices for every i from 2 through n−1. It also gives a [sufficient condition](CATERPILLARS.md#a-sufficient-condition-with-gaps) for some profiles with interior zeros.

For example, attach 2, 2, 11, 2 and 2 leaves to five consecutive vertices. This gives a 24-vertex tree of diameter six. The checker labels the spine 0, 23, 21, 8, 6 and outputs paths on 2 through 23 vertices. The two vertices of degree four prevent the even-child condition from holding at every nonroot vertex under any rooting.

The [earlier construction](https://github.com/1337isnot1337/solved-conjectures/pull/2330) supplies the initial paths and switches. Here the number of children of the next spine vertex determines the label that continues the spine. This permits single-edge and paired-edge switches in the same packing, on disjoint sets of paths. The case of an arbitrary largest tree and the [full tree packing conjecture](https://www.erdosproblems.com/743) remain open.

## Reproduction

Run in this directory. The checks use the Python standard library and C++20. They were run with CPython 3.14.2 and Apple Clang 21.0.0.

```sh
python3 -I -B check_caterpillars.py 2 2 11 2 2
python3 -I -B check_caterpillars.py
python3 -I -B edge_cases.py
build_dir=$(mktemp -d)
c++ -std=c++20 -Wall -Wextra -Werror -O2 audit.cpp -o "$build_dir/audit"
"$build_dir/audit"
python3 -I -B direct_fish.py
```

| Check | Expected result |
| --- | --- |
| [Construction](check_caterpillars.py) | All 17,690 positive ordered profiles through n = 21 pass. With interior zeros allowed through n = 16, 13,059 pass and 3,310 lie outside the criterion. The two samples overlap. |
| [Negative and boundary tests](edge_cases.py) | Reject all eight damaged packings, pass 24 orientation and boundary checks, and exercise three command-line cases. |
| [Reverse labelling](audit.cpp) | Through n = 22, accept 682,301 profiles including 28,635 positive ones. The 366,254 remaining orientations are outside the criterion. Check 143,012,340 host edges in the accepted packings. |
| [Half-complete graph comparison](direct_fish.py) | For (2, 2, 2t+1, 2, 2), find two ordered spine placements at t = 1 and none for the sampled t ≥ 5. The script tests t from 1 through 12 and then 16, 20, 25, 30, 40 and 60. |

The Python checker reconstructs the prescribed tree and compares the multiset of edges with all pairs of vertices. The C++ check generates compositions of n−2, labels from the opposite end and colours the actual complement. Each colour must give an acyclic graph of maximum degree two with exactly two endpoints, and each required length must appear once. Failure of the sufficient condition in an orientation gives no impossibility result.

The last program checks the [comparison with one recursive step](CATERPILLARS.md#a-limit-of-the-half-complete-graph-step) by enumerating placements directly. These finite checks support the written arguments. They cannot establish the all-orders statements or novelty.

## Credits

Mikita Aharodni initiated this investigation and is sharing the candidate for review. OpenAI Codex developed the construction, drafted the proof and literature comparison, and wrote and ran both implementations and the additional tests in the same session. The [source and scope discussion](CATERPILLARS.md#comparison-with-previous-constructions) credits the earlier results and describes the limits of the literature search.
