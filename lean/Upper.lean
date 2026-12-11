import Init

/-!
# An upper bound for SubsetConnectivity

For every n ≥ 4, `SubsetConnectivity.upperBound` constructs n − 2 distinct
spanning trees on the labels 0, ..., n − 1. Every nonempty subset induces
a connected subgraph of at least one tree.

The labels are natural numbers. `SpanningTree n T` requires exactly the
labels below n. A subset is a Boolean function on labels, with its values
outside this interval irrelevant. Every subset of the finite label set has
such a representation.

A tree is encoded by a starting vertex and successive leaf attachments.
`Legal` checks freshness and membership of the attachment point. We also
prove connectivity by walks and acyclicity by the induced-subgraph leaf
criterion. Pairwise distinctness is witnessed by an actual edge difference.
-/

namespace SubsetConnectivity

inductive Tree where
  | point (x : Nat)
  | leaf (old : Tree) (x parent : Nat)

def Has : Tree → Nat → Prop
  | .point a, i => i = a
  | .leaf T x _, i => i = x ∨ Has T i

def Edge : Tree → Nat → Nat → Prop
  | .point _, _, _ => False
  | .leaf T x p, i, j =>
      Edge T i j ∨ (i = x ∧ j = p) ∨ (i = p ∧ j = x)

/-- The starting vertex is unrestricted. A new endpoint has to be fresh,
and its unique parent has to be a vertex of the old tree. -/
def Legal : Tree → Prop
  | .point _ => True
  | .leaf T x p => Legal T ∧ ¬ Has T x ∧ Has T p

abbrev Subset := Nat → Bool

/-- Finite walks in the induced subgraph, with every visited label selected. -/
inductive Walk (T : Tree) (s : Subset) : Nat → Nat → Prop where
  | stay {i} : s i = true → Walk T s i i
  | step {i j} : s i = true → s j = true → Edge T i j → Walk T s i j
  | reverse {i j} : Walk T s i j → Walk T s j i
  | append {i j k} : Walk T s i j → Walk T s j k → Walk T s i k

def Connected (T : Tree) (s : Subset) : Prop :=
  ∀ i j, Has T i → Has T j → s i = true → s j = true → Walk T s i j

/-- Every nonempty induced subgraph has a vertex with at most one neighbor.
In particular, the vertices of a cycle could never form such a subgraph. -/
def Acyclic (T : Tree) : Prop :=
  ∀ s : Subset, (∃ i, Has T i ∧ s i = true) →
    ∃ i, Has T i ∧ s i = true ∧
      ∀ j k, s j = true → s k = true → Edge T i j → Edge T i k → j = k

def Spans (n : Nat) (T : Tree) : Prop :=
  Legal T ∧ ∀ i, Has T i ↔ i < n

/-- An undirected edge relation with no loops. -/
def Simple (T : Tree) : Prop :=
  (∀ i j, Edge T i j → Edge T j i) ∧ (∀ i, ¬ Edge T i i)

def SpanningTree (n : Nat) (T : Tree) : Prop :=
  Spans n T ∧ Simple T ∧ Connected T (fun _ => true) ∧ Acyclic T

/-- A separating edge ensures graph-level distinctness even if two different
attachment orders happen to encode the same undirected graph. -/
def Separates (n : Nat) (T U : Tree) : Prop :=
  ∃ i j, i < n ∧ j < n ∧ Edge T i j ∧ ¬ Edge U i j

theorem legal_simple {T : Tree} (good : Legal T) : Simple T := by
  induction T with
  | point _ => exact ⟨fun _ _ h => False.elim h, fun _ h => h⟩
  | leaf T x p ih =>
    change Legal T ∧ ¬ Has T x ∧ Has T p at good
    obtain ⟨swap, noLoop⟩ := ih good.1
    constructor
    · intro i j h
      change Edge T i j ∨ (i = x ∧ j = p) ∨ (i = p ∧ j = x) at h
      change Edge T j i ∨ (j = x ∧ i = p) ∨ (j = p ∧ i = x)
      rcases h with old | front | back
      · exact .inl (swap i j old)
      · exact .inr (.inr ⟨front.2, front.1⟩)
      · exact .inr (.inl ⟨back.2, back.1⟩)
    · intro i h
      have ne : x ≠ p := fun e => good.2.1 (e.symm ▸ good.2.2)
      change Edge T i i ∨ (i = x ∧ i = p) ∨ (i = p ∧ i = x) at h
      rcases h with old | front | back
      · exact noLoop i old
      · exact ne (front.1.symm.trans front.2)
      · exact ne (back.2.symm.trans back.1)

theorem edge_source {T : Tree} {i j : Nat} (good : Legal T)
    (h : Edge T i j) : Has T i := by
  induction T with
  | point a => exact False.elim h
  | leaf T x p ih =>
    change Legal T ∧ ¬ Has T x ∧ Has T p at good
    change Edge T i j ∨ (i = x ∧ j = p) ∨ (i = p ∧ j = x) at h
    change i = x ∨ Has T i
    rcases h with old | new | back
    · exact Or.inr (ih good.1 old)
    · exact Or.inl new.1
    · exact Or.inr (back.1.symm ▸ good.2.2)

theorem leaf_neighbor {T : Tree} {x p j : Nat} (h : Legal (.leaf T x p))
    (e : Edge (.leaf T x p) x j) : j = p := by
  change Legal T ∧ ¬ Has T x ∧ Has T p at h
  change Edge T x j ∨ (x = x ∧ j = p) ∨ (x = p ∧ j = x) at e
  rcases e with old | here | back
  · exact False.elim (h.2.1 (edge_source h.1 old))
  · exact here.2
  · exact back.2.trans back.1

theorem legal_acyclic {T : Tree} (h : Legal T) : Acyclic T := by
  induction T with
  | point a =>
    intro s nonempty
    obtain ⟨i, hi, si⟩ := nonempty
    exact ⟨i, hi, si, fun _ _ _ _ e _ => False.elim e⟩
  | leaf T x p ih =>
    intro s nonempty
    cases hx : s x with
    | true =>
      refine ⟨x, Or.inl rfl, hx, ?_⟩
      intro j k _ _ ej ek
      exact (leaf_neighbor h ej).trans (leaf_neighbor h ek).symm
    | false =>
      have away : ∀ i, s i = true → i ≠ x := by
        intro i si eq
        rw [eq, hx] at si
        contradiction
      obtain ⟨i, hi, si⟩ := nonempty
      have hi' : Has T i := Or.resolve_left hi (away i si)
      have good : Legal T := And.left h
      obtain ⟨z, hz, sz, unique⟩ := ih good s ⟨i, hi', si⟩
      have trim : ∀ j, s j = true → Edge (.leaf T x p) z j → Edge T z j := by
        intro j sj e
        change Edge T z j ∨ (z = x ∧ j = p) ∨ (z = p ∧ j = x) at e
        rcases e with old | first | last
        · exact old
        · exact False.elim (away z sz first.1)
        · exact False.elim (away j sj last.2)
      refine ⟨z, Or.inr hz, sz, ?_⟩
      intro j k sj sk ej ek
      exact unique j k sj sk (trim j sj ej) (trim k sk ek)

theorem lift_walk {T : Tree} {s : Subset} {i j : Nat}
    (w : Walk T s i j) (x p : Nat) : Walk (.leaf T x p) s i j := by
  induction w with
  | stay hi => exact .stay hi
  | step hi hj e => exact .step hi hj (Or.inl e)
  | reverse _ ih => exact .reverse ih
  | append _ _ ih₁ ih₂ => exact .append ih₁ ih₂

/-- The recursive certificate checks the attachment point only if the
new leaf and some old vertex have both been selected. -/
def hit : Tree → Subset → Bool
  | .point a, s => s a
  | .leaf T x _, s => s x || hit T s

def ok : Tree → Subset → Bool
  | .point _, _ => true
  | .leaf T x p, s => ok T s && (!(s x && hit T s) || s p)

private theorem split_and {a b : Bool} :
    (a && b) = true → a = true ∧ b = true := by
  cases a <;> cases b <;> decide

theorem hit_of_selected {T : Tree} {i : Nat} {s : Subset}
    (hi : Has T i) (si : s i = true) : hit T s = true := by
  induction T with
  | point a =>
    change i = a at hi
    rw [hi] at si
    exact si
  | leaf T x p ih =>
    change (s x || hit T s) = true
    change i = x ∨ Has T i at hi
    rcases hi with e | old
    · rw [e] at si
      rw [si] <;> rfl
    · rw [ih old]
      cases s x <;> rfl

theorem ok_connected {T : Tree} {s : Subset} (h : Legal T)
    (test : ok T s = true) : Connected T s := by
  induction T with
  | point a =>
    intro i j hi hj si _
    change i = a at hi
    change j = a at hj
    rw [hj.trans hi.symm]
    exact .stay si
  | leaf T x p ih =>
    change Legal T ∧ ¬ Has T x ∧ Has T p at h
    change (ok T s && (!(s x && hit T s) || s p)) = true at test
    obtain ⟨old, guard⟩ := split_and test
    have conn := ih h.1 old
    have fromLeaf : ∀ j, Has T j → s x = true → s j = true →
        Walk (.leaf T x p) s x j := by
      intro j hj sx sj
      have sp : s p = true := by
        rw [sx, hit_of_selected hj sj] at guard
        exact guard
      have edge : Edge (.leaf T x p) x p := Or.inr (Or.inl ⟨rfl, rfl⟩)
      exact .append (.step sx sp edge) (lift_walk (conn p j h.2.2 hj sp sj) x p)
    intro i j hi hj si sj
    change i = x ∨ Has T i at hi
    change j = x ∨ Has T j at hj
    rcases hi with rfl | hi <;> rcases hj with rfl | hj
    · exact .stay si
    · exact fromLeaf _ hj si sj
    · exact .reverse (fromLeaf _ hi sj si)
    · exact lift_walk (conn _ _ hi hj si sj) _ _

theorem all_ok (T : Tree) : ok T (fun _ => true) = true := by
  induction T with
  | point _ => rfl
  | leaf T x p ih =>
    change (ok T (fun _ => true) && (!(true && hit T (fun _ => true)) || true)) = true
    rw [ih]
    cases hit T (fun _ => true) <;> rfl

theorem spanning_of_spans {n : Nat} {T : Tree} (h : Spans n T) : SpanningTree n T :=
  ⟨h, legal_simple h.1, ok_connected h.1 (all_ok T), legal_acyclic h.1⟩

/-! ## The four-vertex base case -/

/-- The paths 0-1-2-3 and 2-0-3-1. -/
def pathA := Tree.leaf (.leaf (.leaf (.point 0) 1 0) 2 1) 3 2
def pathB := Tree.leaf (.leaf (.leaf (.point 2) 0 2) 3 0) 1 3

private theorem below {i k : Nat} : i < k + 1 ↔ i = k ∨ i < k := by
  constructor
  · intro h
    rcases Nat.lt_or_eq_of_le (Nat.le_of_lt_succ h) with lt | eq
    · exact Or.inr lt
    · exact Or.inl eq
  · intro h
    rcases h with eq | lt
    · rw [eq]
      exact Nat.lt_succ_self _
    · exact Nat.lt_succ_of_lt lt

private theorem four (i : Nat) : i = 3 ∨ i = 2 ∨ i = 1 ∨ i = 0 ↔ i < 4 := by
  constructor
  · intro h
    rcases h with rfl | rfl | rfl | rfl <;> decide
  · intro h
    rcases below.mp h with e | h
    · exact .inl e
    apply Or.inr
    rcases below.mp h with e | h
    · exact .inl e
    apply Or.inr
    rcases below.mp h with e | h
    · exact .inl e
    exact .inr ((below.mp h).resolve_right (Nat.not_lt_zero i))

theorem spans_A : Spans 4 pathA := by
  constructor
  · dsimp only [pathA, Legal, Has]
    decide
  · intro i
    exact four i

theorem spans_B : Spans 4 pathB := by
  constructor
  · dsimp only [pathB, Legal, Has]
    decide
  · intro i
    change (i = 1 ∨ i = 3 ∨ i = 0 ∨ i = 2) ↔ i < 4
    constructor
    · intro h
      apply (four i).mp
      rcases h with b | d | a | c
      · exact .inr (.inr (.inl b))
      · exact .inl d
      · exact .inr (.inr (.inr a))
      · exact .inr (.inl c)
    · intro h
      rcases (four i).mpr h with d | c | b | a
      · exact .inr (.inl d)
      · exact .inr (.inr (.inr c))
      · exact .inl b
      · exact .inr (.inr (.inl a))

theorem base_ok (s : Subset) : ok pathA s = true ∨ ok pathB s = true := by
  dsimp only [pathA, pathB, ok, hit]
  cases s 0 <;> cases s 1 <;> cases s 2 <;> cases s 3 <;> decide

/-! ## Extending the family by one vertex -/

/-- A star with center c and leaves 0, ..., k − 1, used only for k ≤ c. -/
def star (c : Nat) : Nat → Tree
  | 0 => .point c
  | k+1 => .leaf (star c k) k c

theorem star_has (c k i : Nat) : Has (star c k) i ↔ i = c ∨ i < k := by
  induction k with
  | zero =>
    exact ⟨Or.inl, fun h => h.resolve_right (Nat.not_lt_zero i)⟩
  | succ k ih =>
    change (i = k ∨ Has (star c k) i) ↔ i = c ∨ i < k+1
    constructor
    · intro h
      rcases h with eq | h
      · exact .inr (below.mpr (.inl eq))
      · exact (ih.mp h).imp_right Nat.lt_succ_of_lt
    · intro h
      rcases h with eq | lt
      · exact .inr (ih.mpr (.inl eq))
      · exact (below.mp lt).imp_right fun h => ih.mpr (.inr h)

theorem star_legal (c k : Nat) (h : k ≤ c) : Legal (star c k) := by
  induction k with
  | zero => exact True.intro
  | succ k ih =>
    have lt : k < c := h
    refine ⟨ih (Nat.le_of_lt lt), ?_, (star_has c k c).mpr (.inl rfl)⟩
    intro bad
    exact ((star_has c k k).mp bad).elim (Nat.ne_of_lt lt) (Nat.lt_irrefl k)

theorem star_spans (n : Nat) : Spans (n+1) (star n n) :=
  ⟨star_legal n n (Nat.le_refl n), fun i => (star_has n n i).trans below.symm⟩

theorem star_ok (c k : Nat) (s : Subset) (sc : s c = true) : ok (star c k) s = true := by
  induction k with
  | zero => rfl
  | succ k ih =>
    change (ok (star c k) s && (!(s k && hit (star c k) s) || s c)) = true
    rw [ih, sc]
    cases s k <;> cases hit (star c k) s <;> rfl

def grow (n : Nat) (T : Tree) := Tree.leaf T n 0

theorem grow_spans {n : Nat} {T : Tree} (hn : 0 < n) (h : Spans n T) :
    Spans (n+1) (grow n T) := by
  constructor
  · exact ⟨h.1, fun hx => Nat.lt_irrefl n ((h.2 n).mp hx), (h.2 0).mpr hn⟩
  · intro i
    change (i = n ∨ Has T i) ↔ i < n + 1
    exact ⟨fun g => below.mpr (g.imp_right (h.2 i).mp),
      fun lt => (below.mp lt).imp_right (h.2 i).mpr⟩

theorem grow_ok {n : Nat} {T : Tree} {s : Subset}
    (sn : s n = false) (old : ok T s = true) : ok (grow n T) s = true := by
  change (ok T s && (!(s n && hit T s) || s 0)) = true
  rw [old, sn] <;> rfl

/-- family k is the explicit list for n = k + 4. -/
def family : Nat → List Tree
  | 0 => [pathA, pathB]
  | k+1 => star (k+4) (k+4) :: (family k).map (grow (k+4))

/- These elementary list facts are proved directly to keep the dependency
   audit of the main theorem entirely free of axioms. -/
private theorem memCons {T U : Tree} {ts : List Tree}
    (h : T ∈ U :: ts) : T = U ∨ T ∈ ts := by
  cases h with
  | head => exact .inl rfl
  | tail _ h => exact .inr h

private theorem memMap {f : Tree → Tree} {T : Tree} {ts : List Tree} :
    T ∈ ts.map f ↔ ∃ U, U ∈ ts ∧ f U = T := by
  induction ts with
  | nil =>
    constructor
    · intro h
      cases h
    · intro h
      obtain ⟨_, impossible, _⟩ := h
      cases impossible
  | cons V ts ih =>
    constructor
    · intro h
      rcases memCons h with e | old
      · exact ⟨V, .head _, e.symm⟩
      · obtain ⟨U, hu, e⟩ := ih.mp old
        exact ⟨U, .tail _ hu, e⟩
    · intro h
      obtain ⟨U, hu, e⟩ := h
      rcases memCons hu with rfl | old
      · rw [← e]
        exact .head _
      · exact .tail _ (ih.mpr ⟨U, old, e⟩)

private theorem mapLength (ts : List Tree) (f : Tree → Tree) :
    (ts.map f).length = ts.length := by
  induction ts with
  | nil => rfl
  | cons _ _ ih => exact congrArg Nat.succ ih

theorem family_length (k : Nat) : (family k).length = k+2 := by
  induction k with
  | zero => rfl
  | succ k ih =>
    exact congrArg Nat.succ ((mapLength (family k) (grow (k+4))).trans ih)

theorem family_spans (k : Nat) : ∀ T, T ∈ family k → Spans (k+4) T := by
  induction k with
  | zero =>
    intro T ht
    rcases memCons ht with eq | ht
    · exact eq.symm ▸ spans_A
    · rcases memCons ht with eq | hn
      · exact eq.symm ▸ spans_B
      · cases hn
  | succ k ih =>
    intro T ht
    rw [family] at ht
    rcases memCons ht with eq | ht
    · rw [eq]
      exact star_spans (k+4)
    · obtain ⟨U, hu, eq⟩ := memMap.mp ht
      rw [← eq]
      exact grow_spans (Nat.zero_lt_succ _) (ih U hu)

theorem family_ok (k : Nat) (s : Subset) : ∃ T, T ∈ family k ∧ ok T s = true := by
  induction k with
  | zero =>
    rcases base_ok s with a | b
    · exact ⟨pathA, List.Mem.head _, a⟩
    · exact ⟨pathB, List.Mem.tail _ (.head _), b⟩
  | succ k ih =>
    rw [family]
    cases h : s (k+4) with
    | true => exact ⟨_, .head _, star_ok (k+4) (k+4) s h⟩
    | false =>
      obtain ⟨T, ht, old⟩ := ih
      exact ⟨grow (k+4) T, .tail _ (memMap.mpr ⟨T, ht, rfl⟩), grow_ok h old⟩

/-! ## The trees are distinct as undirected graphs -/

theorem star_edge {c k i : Nat} (h : i < k) : Edge (star c k) c i := by
  induction k with
  | zero => exact False.elim (Nat.not_lt_zero i h)
  | succ k ih =>
    rcases below.mp h with eq | lt
    · exact Or.inr (Or.inr ⟨rfl, eq⟩)
    · exact Or.inl (ih lt)

theorem grow_separates {n : Nat} {T U : Tree} (h : Separates n T U) :
    Separates (n+1) (grow n T) (grow n U) := by
  obtain ⟨i, j, hi, hj, yes, no⟩ := h
  refine ⟨i, j, Nat.lt_succ_of_lt hi, Nat.lt_succ_of_lt hj, Or.inl yes, ?_⟩
  intro e
  change Edge U i j ∨ (i = n ∧ j = 0) ∨ (i = 0 ∧ j = n) at e
  rcases e with old | left | right
  · exact no old
  · exact Nat.ne_of_lt hi left.1
  · exact Nat.ne_of_lt hj right.2

theorem map_separates {n : Nat} {ts : List Tree} (h : ts.Pairwise (Separates n)) :
    (ts.map (grow n)).Pairwise (Separates (n+1)) := by
  induction ts with
  | nil => exact List.Pairwise.nil
  | cons T ts ih =>
    obtain ⟨head, tail⟩ := List.pairwise_cons.mp h
    apply List.pairwise_cons.mpr
    refine ⟨?_, ih tail⟩
    intro U hu
    obtain ⟨V, hv, eq⟩ := memMap.mp hu
    rw [← eq]
    exact grow_separates (head V hv)

theorem family_distinct (k : Nat) : (family k).Pairwise (Separates (k+4)) := by
  induction k with
  | zero =>
    apply List.pairwise_cons.mpr
    constructor
    · intro T ht
      rcases memCons ht with eq | empty
      · rw [eq]
        refine ⟨0, 1, by decide, by decide, ?_, ?_⟩ <;>
          dsimp only [pathA, pathB, Edge] <;> decide
      · cases empty
    · exact List.Pairwise.cons (fun _ h => nomatch h) .nil
  | succ k ih =>
    rw [family]
    apply List.pairwise_cons.mpr
    refine ⟨?_, map_separates ih⟩
    intro T ht
    obtain ⟨U, hu, eq⟩ := memMap.mp ht
    rw [← eq]
    have h1 : 1 < k+4 := Nat.succ_lt_succ (Nat.zero_lt_succ _)
    refine ⟨k+4, 1, Nat.lt_succ_self _, Nat.lt_succ_of_lt h1, star_edge h1, ?_⟩
    intro e
    have legal := (grow_spans (Nat.zero_lt_succ _) (family_spans k U hu)).1
    have impossible : 1 = 0 := leaf_neighbor legal e
    cases impossible

private theorem four_le {n : Nat} (h : 4 ≤ n) : ∃ k : Nat, n = k+4 := by
  induction h with
  | refl => exact ⟨0, rfl⟩
  | step _ ih =>
    obtain ⟨k, e⟩ := ih
    exact ⟨k+1, congrArg Nat.succ e⟩

/-- The upper bound for arbitrary n. The walk in the conclusion stays
entirely in the prescribed subset of the n labels. -/
theorem upperBound (n : Nat) (hn : 4 ≤ n) :
    ∃ ts : List Tree, ts.length = n - 2 ∧
      (∀ T, T ∈ ts → SpanningTree n T) ∧ ts.Pairwise (Separates n) ∧
      ∀ s : Subset, (∃ i, i < n ∧ s i = true) →
        ∃ T, T ∈ ts ∧ Connected T s := by
  obtain ⟨k, rfl⟩ := four_le hn
  refine ⟨family k, family_length k, ?_, family_distinct k, ?_⟩
  · intro T ht
    exact spanning_of_spans (family_spans k T ht)
  · intro s _
    obtain ⟨T, ht, passes⟩ := family_ok k s
    exact ⟨T, ht, ok_connected (family_spans k T ht).1 passes⟩

end SubsetConnectivity

#print axioms SubsetConnectivity.upperBound
