# Which statements have been checked in Lean 4?

The [manuscript](../proof/proof.md) establishes its lower bound using an equivariant chain map. This directory covers the complete construction for the upper bound and several parts of the lower-bound argument. There is no Lean theorem here asserting the full equality for all orders.

## Reproduction

The files use Lean 4.36.0 and its bundled libraries. The [toolchain file](lean-toolchain) is local to this directory. With that toolchain available, run `sh tasks/tree-covers/check.sh lean` at the root of `mathematical-proofs` or use the following commands in `tasks/tree-covers/lean`.

```sh
lean --version
for file in Upper Geometry Counting Trace Terminal
do
  lean -j1 -DwarningAsError=true "$file.lean" || exit 1
done
```

The final `#print axioms` commands display the dependencies of the named results. On the tested toolchain, the upper bound and the abstract Helly implication have no axiom dependencies. The other reported lists are subsets of `propext`, `Classical.choice` and `Quot.sound`. No additional axiom, placeholder proof or native decision procedure is required.

## Statements and hypotheses

| File | Checked conclusion | Scope |
| --- | --- | --- |
| [Upper.lean](Upper.lean) | `SubsetConnectivity.upperBound` | For every n ≥ 4, constructs n − 2 pairwise edge-distinct spanning trees. For every nonempty subset of labels, one of the trees connects every two of its vertices with a walk inside the subset. |
| [Geometry.lean](Geometry.lean) | `admissible_mono`, `carrier_exclusion`, `helly`, `twins`, `impossible_pair`, `oddCycleChoice` | Includes a deepest-vertex argument from rooted path and order properties, the leaf exchange on maximal independent sets, and a choice at distance zero or two for periodic independent dominating sets. The support implications are inputs to the exclusion lemma. |
| [Counting.lean](Counting.lean) | `joinBound`, `obstructionBelowRange`, `cycleSlots` | Derives the dimension inequality for unbounded natural parameters, including the exceptional case r = 4. The record `Counts` states the degree identities, packing bound and other graph consequences used as inputs. |
| [Trace.lean](Trace.lean) | `TreeTrace.supertrace_eq_one`, `TreeTrace.no_disjoint_carriers` | Proves the alternating-trace contradiction with rational matrices from the chain map, augmentation, support and chain contraction identities. The rank-one correction accounts for ordinary homology in degree zero. |
| [Terminal.lean](Terminal.lean) | `TreeCovers.Terminal.noSixth` | For each of eight explicit records, the three uncovered demands are incompatible with any sixth graph having at most four edges on the relevant five vertices. The input records are checked by kernel reduction. |

## What remains outside the formalization

The construction of the equivariant map, simplicial retractions, homology calculations, graph decomposition giving the counting hypotheses, geometric contraction and return map are mathematical arguments in the paper. In particular, a proof of the linear-algebra implication alone does not give the required maps. The formalized lemmas have yet to be joined by a proof deriving all their inputs from an arbitrary cover.

For the finite search, [compare.py](../checks/compare.py) matches the Lean records against [terminal.txt](../checks/terminal.txt) and [terminal.py](../checks/terminal.py) checks the decoded trees by reachability. Exhaustiveness of the search and the interpretation of the forest edge bound rely on the [finite argument](../search/README.md).
