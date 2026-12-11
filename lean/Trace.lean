import Init

/-!
# The trace obstruction for the tree-cover argument

This file proves the linear algebra in Section 5 over the rational numbers.
It uses only Lean's core library. The two main statements are
`TreeTrace.supertrace_eq_one` and `TreeTrace.no_disjoint_carriers`.

Encoding. Group the ordinary chains in even degrees into one space and those
in odd degrees into another. Choose one orientation per cell. The two finite
basis types of the cubical space Q are E and O. A matrix has its output
index first. Thus d₀ : Mat O E lowers degree on even chains and d₁ : Mat E O
lowers degree on odd chains. The maps h₀, h₁ raise degree. Augmentation ε is
one on vertices and zero on all other even cells. The column b can be a
chosen vertex. More generally the proof only uses ε b = 1.

The contraction hypotheses say 1 = b ε + h d + d h on even chains and
1 = d h + h d on odd chains. This is the ordinary (unaugmented) complex:
the rank-one correction b ε accounts for H₀. We need neither a choice of
homology bases nor a hypothesis about any trace. The argument works even
without separately assuming d² = 0, since only these two identities and
the chain-map and augmentation equations enter the calculation.

In the last theorem U and V index even and odd simplices of the auxiliary
complex. F goes from cubes to simplices, and D goes back. The support
hypothesis says that if a simplex occurs in F(c), then c does not occur
in its image under D. The proof derives the zero diagonal of D F.

The existence of a contraction, the construction of the two chain maps,
and the geometric support property are inputs from the mathematical
argument. This file does not establish those topological statements.
-/

namespace TreeTrace

/-- An explicit finite basis enumeration, including the empty basis. -/
structure Basis (ι : Type) where
  rows : List ι
  nodup : rows.Nodup
  complete : ∀ i : ι, i ∈ rows

abbrev Mat (α β : Type) := α → β → Rat

variable {α β γ δ : Type}

/-- Finite sum, without any dependence on a finite-set library. -/
def total : List α → (α → Rat) → Rat
  | [], _ => 0
  | i :: is, f => f i + total is f

theorem total_congr (xs : List α) {f g : α → Rat}
    (h : ∀ i, f i = g i) : total xs f = total xs g := by
  induction xs with
  | nil => rfl
  | cons i is ih => rw [total, total, h i, ih]

theorem total_zero (xs : List α) : total xs (fun _ => 0) = 0 := by
  induction xs with
  | nil => rfl
  | cons i is ih => rw [total, ih, Rat.zero_add]

theorem total_add (xs : List α) (f g : α → Rat) :
    total xs (fun i => f i + g i) = total xs f + total xs g := by
  induction xs with
  | nil => exact (Rat.zero_add 0).symm
  | cons i is ih =>
    rw [total, total, total, ih, Rat.add_assoc, Rat.add_left_comm (g i),
      ← Rat.add_assoc]

theorem total_mul (xs : List α) (f : α → Rat) (c : Rat) :
    total xs f * c = total xs (fun i => f i * c) := by
  induction xs with
  | nil => exact Rat.zero_mul c
  | cons i is ih => rw [total, total, Rat.add_mul, ih]

theorem mul_total (xs : List α) (c : Rat) (f : α → Rat) :
    c * total xs f = total xs (fun i => c * f i) := by
  induction xs with
  | nil => exact Rat.mul_zero c
  | cons i is ih => rw [total, total, Rat.mul_add, ih]

theorem total_swap (xs : List α) (ys : List β) (f : α → β → Rat) :
    total xs (fun i => total ys (fun j => f i j)) =
      total ys (fun j => total xs (fun i => f i j)) := by
  induction xs with
  | nil => exact (total_zero ys).symm
  | cons i is ih => simp only [total, total_add, ih]

theorem total_pick [DecidableEq α] (xs : List α) (i : α) (f : α → Rat)
    (nd : xs.Nodup) :
    total xs (fun j => (if i = j then (1 : Rat) else 0) * f j) =
      if i ∈ xs then f i else 0 := by
  induction xs with
  | nil => simp [total]
  | cons j js ih =>
    have hj := (List.nodup_cons.mp nd).1
    have hjs := (List.nodup_cons.mp nd).2
    rw [total, ih hjs]
    by_cases h : i = j
    · subst j
      simp [hj, Rat.add_zero]
    · simp [List.mem_cons, h, Rat.zero_add]

def mm (ys : List β) (A : Mat α β) (B : Mat β γ) : Mat α γ :=
  fun i j => total ys (fun k => A i k * B k j)

def plus (A B : Mat α β) : Mat α β := fun i j => A i j + B i j

def eye [DecidableEq α] : Mat α α := fun i j => if i = j then 1 else 0

def outer (u v : α → Rat) : Mat α α := fun i j => u i * v j

def tr (xs : List α) (A : Mat α α) : Rat := total xs (fun i => A i i)

/-- Equality of row covectors v A = w, evaluated on every input column. -/
def Preserves (xs : List α) (v : α → Rat) (A : Mat α β) (w : β → Rat) : Prop :=
  ∀ j, total xs (fun i => v i * A i j) = w j

theorem eye_mm [DecidableEq α] (x : Basis α) (A : Mat α β) :
    mm x.rows eye A = A := by
  funext i j
  exact (total_pick x.rows i (fun k => A k j) x.nodup).trans (ite_eq_left (x.complete i))

theorem plus_mm (ys : List β) (A B : Mat α β) (C : Mat β γ) :
    mm ys (plus A B) C = plus (mm ys A C) (mm ys B C) := by
  funext i j
  simp only [mm, plus, Rat.add_mul, total_add]

theorem mm_assoc (ys : List β) (zs : List γ)
    (A : Mat α β) (B : Mat β γ) (C : Mat γ δ) :
    mm zs (mm ys A B) C = mm ys A (mm zs B C) := by
  funext i j
  simp only [mm, total_mul, mul_total, Rat.mul_assoc]
  exact total_swap zs ys (fun k l => A i l * (B l k * C k j))

theorem tr_plus (xs : List α) (A B : Mat α α) :
    tr xs (plus A B) = tr xs A + tr xs B :=
  total_add xs (fun i => A i i) (fun i => B i i)

/-- Cyclicity with rectangular factors, even if the two bases have different sizes. -/
theorem tr_swap (xs : List α) (ys : List β) (A : Mat α β) (B : Mat β α) :
    tr xs (mm ys A B) = tr ys (mm xs B A) := by
  unfold tr mm
  rw [total_swap xs ys (fun i j => A i j * B j i)]
  apply total_congr
  intro j
  apply total_congr
  intro i
  exact Rat.mul_comm _ _

/-- Move a differential D through a chain map, then across the trace. -/
theorem tr_cross (xs : List α) (ys : List β) (C : Mat α β) (D : Mat β α)
    (A : Mat α α) (B : Mat β β) (comm : mm xs D A = mm ys B D) :
    tr xs (mm xs (mm ys C D) A) = tr ys (mm ys (mm xs D C) B) := by
  rw [mm_assoc, comm, ← mm_assoc, tr_swap xs ys, ← mm_assoc]

/-- The rank-one summand contributes exactly the augmented weight of b. -/
theorem tr_projection (xs : List α) (b ε : α → Rat) (A : Mat α α)
    (aug : Preserves xs ε A ε) (unitWeight : total xs (fun i => ε i * b i) = 1) :
    tr xs (mm xs (outer b ε) A) = 1 := by
  refine Eq.trans ?_ unitWeight
  unfold tr mm outer
  apply total_congr
  intro i
  simp only [Rat.mul_assoc]
  rw [← mul_total xs (b i) (fun j => ε j * A j i), aug i, Rat.mul_comm]

theorem tr_zero (xs : List α) (A : Mat α α) (diag : ∀ i, A i i = 0) :
    tr xs A = 0 :=
  (total_congr xs (f := fun i => A i i) (g := fun _ => 0) diag).trans (total_zero xs)

variable {E O : Type} [DecidableEq E] [DecidableEq O]

/-- The supertrace of an augmentation-preserving chain endomorphism is one
whenever the complex admits the specified contraction onto a point. -/
theorem supertrace_eq_one
    (e : Basis E) (o : Basis O) (d₀ : Mat O E) (d₁ : Mat E O)
    (h₀ : Mat O E) (h₁ : Mat E O) (b ε : E → Rat)
    (A : Mat E E) (B : Mat O O)
    (unitWeight : total e.rows (fun i => ε i * b i) = 1)
    (contractE : plus (outer b ε)
      (plus (mm o.rows h₁ d₀) (mm o.rows d₁ h₀)) = eye)
    (contractO : plus (mm e.rows d₀ h₁) (mm e.rows h₀ d₁) = eye)
    (chainE : mm e.rows d₀ A = mm o.rows B d₀)
    (chainO : mm o.rows d₁ B = mm e.rows A d₁)
    (aug : Preserves e.rows ε A ε) :
    tr e.rows A - tr o.rows B = 1 := by
  -- Postcompose A and B with the two contraction identities.
  have he := congrArg (fun M => tr e.rows (mm e.rows M A)) contractE
  have ho := congrArg (fun M => tr o.rows (mm o.rows M B)) contractO
  rw [eye_mm e, plus_mm, plus_mm, tr_plus, tr_plus,
      tr_projection e.rows b ε A aug unitWeight] at he
  rw [eye_mm o, plus_mm, tr_plus] at ho
  -- The two off-parity terms coincide, in order, with the entire odd trace.
  rw [tr_cross e.rows o.rows h₁ d₀ A B chainE,
      ← tr_cross o.rows e.rows h₀ d₁ B A chainO, ho] at he
  rw [← he, Rat.add_sub_cancel]

theorem no_zero_diagonal
    (e : Basis E) (o : Basis O) (d₀ : Mat O E) (d₁ : Mat E O)
    (h₀ : Mat O E) (h₁ : Mat E O) (b ε : E → Rat)
    (A : Mat E E) (B : Mat O O)
    (unitWeight : total e.rows (fun i => ε i * b i) = 1)
    (contractE : plus (outer b ε)
      (plus (mm o.rows h₁ d₀) (mm o.rows d₁ h₀)) = eye)
    (contractO : plus (mm e.rows d₀ h₁) (mm e.rows h₀ d₁) = eye)
    (chainE : mm e.rows d₀ A = mm o.rows B d₀)
    (chainO : mm o.rows d₁ B = mm e.rows A d₁)
    (aug : Preserves e.rows ε A ε)
    (zeroE : ∀ i, A i i = 0) (zeroO : ∀ i, B i i = 0) : False := by
  have h := supertrace_eq_one e o d₀ d₁ h₀ h₁ b ε A B
    unitWeight contractE contractO chainE chainO aug
  rw [tr_zero _ _ zeroE, tr_zero _ _ zeroO, Rat.sub_self] at h
  exact (by decide : (0 : Rat) ≠ 1) h

/-! ## Passing from the two carrier maps to the endomorphism -/

/-- Two commutative squares for the boundary give a commutative square
for the composite. This is used once for each parity. -/
theorem compose_chain (xs : List α) (ys : List β) (us : List γ) (vs : List δ)
    (d : Mat β α) (s : Mat δ γ)
    (F : Mat γ α) (G : Mat δ β) (D : Mat α γ) (H : Mat β δ)
    (forward : mm us s F = mm ys G d)
    (backward : mm xs d D = mm vs H s) :
    mm xs d (mm us D F) = mm ys (mm vs H G) d := by
  rw [← mm_assoc, backward, mm_assoc, forward, ← mm_assoc]

theorem compose_aug (xs : List α) (ys : List β)
    (ε : α → Rat) (η : β → Rat) (F : Mat β α) (D : Mat α β)
    (forward : Preserves ys η F ε) (backward : Preserves xs ε D η) :
    Preserves xs ε (mm ys D F) ε := by
  let row : Mat Unit α := fun _ i => ε i
  let mid : Mat Unit β := fun _ i => η i
  have step : mm xs row D = mid := by
    funext u j
    exact backward j
  intro i
  change mm xs row (mm ys D F) () i = ε i
  rw [← mm_assoc, step]
  exact forward i

/-- A forbidden return through every intermediate simplex forces each
diagonal entry of the composite to vanish term by term. -/
theorem diagonal_from_support (ys : List β) (F : Mat β α) (D : Mat α β)
    (avoid : ∀ i j, F j i ≠ 0 → D i j = 0) :
    ∀ i, mm ys D F i i = 0 := by
  intro i
  refine Eq.trans ?_ (total_zero ys)
  unfold mm
  apply total_congr
  intro j
  by_cases h : F j i = 0
  · rw [h, Rat.mul_zero]
  · rw [avoid i j h, Rat.zero_mul]

/-- Algebraic contradiction in Section 5, starting from the separate maps
F and D and their support conditions. No trace identity, diagonal
condition on the composite, or property of its homology is assumed. -/
theorem no_disjoint_carriers {U V : Type}
    (e : Basis E) (o : Basis O) (u : Basis U) (v : Basis V)
    (d₀ : Mat O E) (d₁ : Mat E O) (s₀ : Mat V U) (s₁ : Mat U V)
    (h₀ : Mat O E) (h₁ : Mat E O) (b ε : E → Rat) (η : U → Rat)
    (F₀ : Mat U E) (F₁ : Mat V O) (D₀ : Mat E U) (D₁ : Mat O V)
    (unitWeight : total e.rows (fun i => ε i * b i) = 1)
    (contractE : plus (outer b ε)
      (plus (mm o.rows h₁ d₀) (mm o.rows d₁ h₀)) = eye)
    (contractO : plus (mm e.rows d₀ h₁) (mm e.rows h₀ d₁) = eye)
    (fEven : mm u.rows s₀ F₀ = mm o.rows F₁ d₀)
    (fOdd : mm v.rows s₁ F₁ = mm e.rows F₀ d₁)
    (dEven : mm e.rows d₀ D₀ = mm v.rows D₁ s₀)
    (dOdd : mm o.rows d₁ D₁ = mm u.rows D₀ s₁)
    (fAug : Preserves u.rows η F₀ ε)
    (dAug : Preserves e.rows ε D₀ η)
    (avoidE : ∀ i j, F₀ j i ≠ 0 → D₀ i j = 0)
    (avoidO : ∀ i j, F₁ j i ≠ 0 → D₁ i j = 0) : False := by
  exact no_zero_diagonal e o d₀ d₁ h₀ h₁ b ε
    (mm u.rows D₀ F₀) (mm v.rows D₁ F₁) unitWeight contractE contractO
    (compose_chain e.rows o.rows u.rows v.rows d₀ s₀ F₀ F₁ D₀ D₁ fEven dEven)
    (compose_chain o.rows e.rows v.rows u.rows d₁ s₁ F₁ F₀ D₁ D₀ fOdd dOdd)
    (compose_aug e.rows u.rows ε η F₀ D₀ fAug dAug)
    (diagonal_from_support u.rows F₀ D₀ avoidE)
    (diagonal_from_support v.rows F₁ D₁ avoidO)

end TreeTrace

#print axioms TreeTrace.supertrace_eq_one
#print axioms TreeTrace.no_zero_diagonal
#print axioms TreeTrace.no_disjoint_carriers
