import Std

/- Selected geometric and combinatorial implications for SubsetConnectivity.
These lemmas do not postulate a covering number or a homology calculation. -/
namespace TreeCovers.Geometry

section Carriers
variable {V I T : Type}

/-- Each coordinate of a cubical cell is represented by its label set,
a singleton for a vertex and a pair for an edge. -/
def Admissible (C : I → V → Prop) (A : V → Prop) : Prop :=
  ∀ i, ∃ v, C i v ∧ ¬ A v

theorem admissible_mono (C B : I → V → Prop) (A : V → Prop)
    (face : ∀ i v, B i v → C i v) (h : Admissible B A) :
    Admissible C A := by
  intro i
  obtain ⟨v,hv,ha⟩ := h i
  exact ⟨v,face i v hv,ha⟩

/-- At cell level, the carrier conditions for F and D imply the
coefficient exclusion used in the trace lemma. A simplex is represented
by its family of vertex subsets. -/
theorem carrier_exclusion (C : I → V → Prop) (τ : (V → Prop) → Prop)
    (owner : (V → Prop) → I) (f d : Rat)
    (forward : f ≠ 0 → ∀ A, τ A → Admissible C A)
    (backward : d ≠ 0 → ∃ A, τ A ∧ ∀ v, C (owner A) v → A v) :
    f ≠ 0 → d = 0 := by
  intro hf
  by_cases hd : d = 0
  · exact hd
  · obtain ⟨A,hA,hinside⟩ := backward hd
    obtain ⟨v,hv,hout⟩ := forward hf A hA (owner A)
    exact False.elim (hout (hinside v hv))

/-- The deepest-root proof of Helly. The inputs describe the ancestor
order in a rooted tree, and the top and path closure of each subtree.
'deepest' is a maximizer in a nonempty finite family. -/
theorem helly (anc : V → V → Prop) (depth : V → Nat)
    (ordered : ∀ {x y z}, anc x z → anc y z → depth x ≤ depth y → anc x y)
    (A : T → V → Prop) (top : T → V)
    (above : ∀ i v, A i v → anc (top i) v)
    (closed : ∀ i v x, A i v → anc (top i) x → anc x v → A i x)
    (meet : ∀ i j, ∃ v, A i v ∧ A j v)
    (deepest : T) (maximal : ∀ i, depth (top i) ≤ depth (top deepest)) :
    ∃ x, ∀ i, A i x := by
  refine ⟨top deepest, ?_⟩
  intro i
  obtain ⟨v,hi,hdeep⟩ := meet i deepest
  have hd := above deepest v hdeep
  exact closed i v (top deepest) hi (ordered (above i v hi) hd (maximal i)) hd

/-- Independence and domination together characterize a maximal
independent set of a loopless graph. Duplicate leaf rows agree. -/
theorem twins (adj : V → V → Prop) (M : V → Prop)
    (maximal : ∀ v, M v ↔ ∀ w, adj v w → ¬ M w)
    (x y : V) (equalRows : ∀ w, adj x w ↔ adj y w) : M x ↔ M y := by
  rw [maximal x, maximal y]
  exact ⟨fun h w hw => h w ((equalRows w).mpr hw),
    fun h w hw => h w ((equalRows w).mp hw)⟩

theorem impossible_pair (adj : V → V → Prop) (X Y : V → Prop)
    (noSingle : ¬ ∃ x, X x ∧ Y x)
    (noPair : ¬ ∃ x y, X x ∧ Y y ∧ x ≠ y ∧ ¬ adj x y) :
    ∀ x y, X x → Y y → x ≠ y ∧ adj x y := by
  intro x y hx hy
  have ne : x ≠ y := by
    intro eq
    exact noSingle ⟨x,hx,eq.symm ▸ hy⟩
  by_cases h : adj x y
  · exact ⟨ne,h⟩
  · exact False.elim (noPair ⟨x,y,hx,hy,ne,h⟩)
end Carriers

/-- A maximal independent set of a cycle, lifted periodically to the
nonnegative integers. Each consecutive triple dominates its middle. -/
structure CycleSet (p : Nat) where
  mem : Nat → Prop
  periodic : ∀ i, mem (i+p) ↔ mem i
  independent : ∀ i, mem i → ¬ mem (i+1)
  dominates : ∀ i, mem i ∨ mem (i+1) ∨ mem (i+2)

/-- The difficult cycle step actually holds at every odd period.
The selected vertices coincide or differ by two, hence are compatible
on an odd cycle of length at least five. -/
theorem oddCycleChoice (q : Nat) (X Y : CycleSet (2*q+1)) :
    ∃ i, (X.mem i ∧ Y.mem i) ∨ (X.mem i ∧ Y.mem (i+2)) ∨
      (Y.mem i ∧ X.mem (i+2)) := by
  apply Classical.byContradiction
  intro bad
  have step : ∀ i, X.mem i → X.mem (i+2) := by
    intro i hi
    have mid : Y.mem (i+1) := by
      rcases Y.dominates i with h|h|h
      · exact False.elim (bad ⟨i,.inl ⟨hi,h⟩⟩)
      · exact h
      · exact False.elim (bad ⟨i,.inr (.inl ⟨hi,h⟩)⟩)
    rcases X.dominates (i+1) with h|h|h
    · exact False.elim (X.independent i hi h)
    · exact h
    · exact False.elim (bad ⟨i+1,.inr (.inr ⟨mid,h⟩)⟩)
  have ex : ∃ i, X.mem i := by
    rcases X.dominates 0 with h|h|h
    · exact ⟨0,h⟩
    · exact ⟨1,h⟩
    · exact ⟨2,h⟩
  obtain ⟨i,hi⟩ := ex
  have every : ∀ t : Nat, X.mem (i+2*t) := by
    intro t
    induction t with
    | zero => exact hi
    | succ t ih =>
      rw [show i+2*t.succ = (i+2*t)+2 by omega]
      exact step _ ih
  have h := every (q+1)
  rw [show i+2*(q+1) = i+1+(2*q+1) by omega] at h
  exact X.independent i hi ((X.periodic (i+1)).mp h)

end TreeCovers.Geometry
#print axioms TreeCovers.Geometry.carrier_exclusion
#print axioms TreeCovers.Geometry.helly
#print axioms TreeCovers.Geometry.twins
#print axioms TreeCovers.Geometry.oddCycleChoice
