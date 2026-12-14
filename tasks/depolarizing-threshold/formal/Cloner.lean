import Std

/-!
# Exact two-output extension criterion, with all denominators cleared

No Mathlib dependency. The scalar identities hold in commutative rings and
the inequalities use linearly ordered commutative rings. Interpret R as the
reals for the channel application. Bit order is reference, output A, output B.

A list of pairs (w,v) denotes the real Gram sum M = ∑ w v vᵀ. The target M
is 36 times a normalized Choi matrix. Thus each marginal on reference and
one output has entries 18 D_q(E_ij)_{xy}. The choice of scale avoids division
and square roots. The translation to complex positive semidefinite matrices
(real parts of vector outer products) and the capacity argument are external.
-/

namespace Depolarizing.Cloner
open Lean Grind Std

variable {R : Type} [CommRing R]

abbrev Vec (R : Type) := Bool → Bool → Bool → R
abbrev Terms (R : Type) := List (R × Vec R)

/-- Sum of a quadratic form over a weighted list of real vectors. -/
def total (f : Vec R → R) : Terms R → R
  | [] => 0
  | (w, v) :: rest => w * f v + total f rest

/-- Component of the reference-A marginal, with B traced out. -/
def keepA (i j x y : Bool) (v : Vec R) : R :=
  v i x false * v j y false + v i x true * v j y true

/-- Component of the reference-B marginal, with A traced out. -/
def keepB (i j x y : Bool) (v : Vec R) : R :=
  v i false x * v j false y + v i true x * v j true y

/-- 18 times the matrix coefficient of the depolarizing map on E_ij. -/
def depol18 (q : R) (i j x y : Bool) : R :=
  (if i = x ∧ j = y then 18 - 24*q else 0) +
  (if i = j ∧ x = y then 12*q else 0)

/-- Endpoint amplitudes at fixed environment bit e, before normalization.
For input i the full output is s |ii,i⟩ + (|01⟩ + |10⟩)|!i⟩. -/
def amp (s : R) (e i a b : Bool) : R :=
  if a = b then (if a = i ∧ e = i then s else 0)
  else if e = !i then 1 else 0

/-- The extra endpoint amplitude for q = 1 is |!i,!i,i⟩. -/
def flip (e i a b : Bool) : R :=
  if a = b ∧ a = !i ∧ e = i then 1 else 0

/-- The six weighted Kraus vectors, grouped by the two endpoint maps. -/
def witness (q : R) : Terms R :=
  [(4 - 4*q, amp 2 false), (4 - 4*q, amp 2 true),
   (4*q - 1, amp (-1) false), (4*q - 1, amp (-1) true),
   (3*(4*q - 1), flip false), (3*(4*q - 1), flip true)]

def hasMarginals (q : R) (ts : Terms R) : Prop :=
  ∀ i j x y : Bool, total (keepA i j x y) ts = depol18 q i j x y ∧
                   total (keepB i j x y) ts = depol18 q i j x y

/-- Both partial traces, including coherences, symbolically for every q. -/
theorem witness_marginals (q : R) : hasMarginals q (witness q) := by
  intro i j x y
  cases i <;> cases j <;> cases x <;> cases y <;>
    simp [witness, total, keepA, keepB, amp, flip, depol18] <;> grind

/-- Tracing both outputs gives 18 times the identity on the reference. -/
theorem witness_trace (q : R) (i j : Bool) :
    total (keepA i j false false) (witness q) +
    total (keepA i j true true) (witness q) = if i = j then 18 else 0 := by
  rw [(witness_marginals q i j false false).1, (witness_marginals q i j true true).1]
  cases i <;> cases j <;> simp [depol18] <;> grind

/-- Independently check the squared normalization 6 of the q = 1/4 cloner. -/
theorem cloner_isometry (i j : Bool) :
    let cs : Terms R := [(1, amp 2 false), (1, amp 2 true)]
    total (keepA i j false false) cs + total (keepA i j true true) cs =
      if i = j then (6 : R) else 0 := by
  cases i <;> cases j <;> simp [total, keepA, amp] <;> grind

/-! Additional single-site identities for notes/extension-distance.md. -/

/-- Amplitudes of the asymmetric cloner with the factor 1/√2 omitted. -/
def asymmetric (u v : R) (e i a b : Bool) : R :=
  (if i = a ∧ b = e then u else 0) + (if i = b ∧ a = e then v else 0)

/-- The two Pauli probabilities are q = 3v²/4 and r = 3u²/4.
Multiplication by 9 here accounts for the missing factor 1/2 in the Gram
matrix and the factor of 18 in depol18. -/
theorem asymmetric_marginals (u v q r : R) (hn : u^2 + v^2 + u*v = 1)
    (hq : 4*q = 3*v^2) (hr : 4*r = 3*u^2) (i j x y : Bool) :
    let ts : Terms R := [(1, asymmetric u v false), (1, asymmetric u v true)]
    9 * total (keepA i j x y) ts = depol18 q i j x y ∧
    9 * total (keepB i j x y) ts = depol18 r i j x y := by
  cases i <;> cases j <;> cases x <;> cases y <;>
    simp [total, keepA, keepB, asymmetric, depol18] <;> grind

/-- Cross contractions of the two unnormalized Bell embeddings.
Each has squared norm 2, so the normalized cross coefficient is 1/2. -/
theorem bell_cross (j k : Bool) :
    let entry := fun i a b =>
      asymmetric (1 : R) 0 j i a b * asymmetric 0 1 k i a b
    entry false false false + entry false false true +
    entry false true false + entry false true true +
    entry true false false + entry true false true +
    entry true true false + entry true true true = if j = k then 1 else 0 := by
  cases j <;> cases k <;> simp [asymmetric] <;> grind

/-- On one principal plane, set z = exp(t), x = √3. In the basis with
P = diag(1,0) and Q projecting onto (1,x)/2, the four entries below are
those of 4 exp(tP) exp(tQ). Check determinant and squared Frobenius norm. -/
theorem plane_invariants (x z : R) (hx : x^2 = 3) :
    let a := z*(3+z)
    let b := z*x*(z-1)
    let c := x*(z-1)
    let d := 1+3*z
    a*d-b*c = 16*z^2 ∧ a^2+b^2+c^2+d^2 = 32*z^2+4*(z^2-1)^2 := by
  dsimp
  grind

abbrev Marginal (R : Type) := Bool → Bool → Bool → Bool → Vec R → R

/-- Twice the unnormalized Bell overlap of one marginal. -/
def bell (m : Marginal R) (v : Vec R) : R :=
  m false false false false v + m false true false true v +
  m true false true false v + m true true true true v

def mass (v : Vec R) : R :=
  keepA false false false false v + keepA false false true true v +
  keepA true true false false v + keepA true true true true v

/-- Exact sum of squares for the two Bell projections on three qubits. -/
theorem bell_sos (v : Vec R) :
    3 * mass v - (bell keepA v + bell keepB v) =
    (v false false false - v true true false - v true false true)^2 +
    (v true true false - v true false true)^2 +
    (v true true true - v false false true - v false true false)^2 +
    (v false false true - v false true false)^2 +
    3 * (v false true true)^2 + 3 * (v true false false)^2 := by
  unfold mass bell keepA keepB
  grind

theorem total_bell (m : Marginal R) (ts : Terms R) :
    total (bell m) ts =
    total (m false false false false) ts + total (m false true false true) ts +
    total (m true false true false) ts + total (m true true true true) ts := by
  induction ts with
  | nil => simp [total] <;> grind
  | cons t ts ih =>
    obtain ⟨w, v⟩ := t
    simp only [total, ih, bell]
    grind

theorem total_mass (ts : Terms R) :
    total mass ts =
    total (keepA false false false false) ts + total (keepA false false true true) ts +
    total (keepA true true false false) ts + total (keepA true true true true) ts := by
  induction ts with
  | nil => simp [total] <;> grind
  | cons t ts ih =>
    obtain ⟨w, v⟩ := t
    simp only [total, ih, mass]
    grind

variable [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

def nonnegativeWeights : Terms R → Prop
  | [] => True
  | (w, _) :: rest => 0 ≤ w ∧ nonnegativeWeights rest

def extendible (q : R) : Prop := ∃ ts : Terms R, nonnegativeWeights ts ∧ hasMarginals q ts

theorem witness_weights (q : R) (lo : 1 ≤ 4*q) (hi : q ≤ 1) :
    nonnegativeWeights (witness q) := by
  simp [nonnegativeWeights, witness] <;> grind

theorem bell_bound (v : Vec R) :
    bell keepA v + bell keepB v ≤ 3 * mass v := by
  rw [← OrderedAdd.sub_nonneg_iff, bell_sos]
  have h1 := OrderedRing.sq_nonneg (a := v false false false - v true true false - v true false true)
  have h2 := OrderedRing.sq_nonneg (a := v true true false - v true false true)
  have h3 := OrderedRing.sq_nonneg (a := v true true true - v false false true - v false true false)
  have h4 := OrderedRing.sq_nonneg (a := v false false true - v false true false)
  have h5 := OrderedRing.sq_nonneg (a := v false true true)
  have h6 := OrderedRing.sq_nonneg (a := v true false false)
  grind

/-- F_RA + F_RB ≤ 3/2 after normalizing the trace. -/
theorem monogamy (ts : Terms R) (h : nonnegativeWeights ts) :
    total (bell keepA) ts + total (bell keepB) ts ≤ 3 * total mass ts := by
  induction ts with
  | nil => simp [total] <;> grind
  | cons t ts ih =>
    obtain ⟨w, v⟩ := t
    have hw := OrderedRing.mul_le_mul_of_nonneg_left (bell_bound v) h.1
    have ht := ih h.2
    simp only [total]
    grind

/-- Equal Bell fidelities cannot exceed 3/4. The overlap is scaled by 2. -/
theorem fidelity_bound (ts : Terms R) (h : nonnegativeWeights ts) (f : R)
    (unit : total mass ts = 1)
    (ha : total (bell keepA) ts = 2*f) (hb : total (bell keepB) ts = 2*f) :
    4*f ≤ 3 := by
  have hm := monogamy ts h
  rw [unit, ha, hb] at hm
  grind

theorem necessary (q : R) (h : extendible q) : 1 ≤ 4*q := by
  obtain ⟨ts, hw, he⟩ := h
  have ha (i j x y : Bool) := (he i j x y).1
  have hb (i j x y : Bool) := (he i j x y).2
  have bound := monogamy ts hw
  rw [total_bell, total_bell, total_mass] at bound
  simp [ha, hb, depol18] at bound
  grind

/-- Exact threshold for the specified real Gram extension, not for Q. -/
theorem extension_iff (q : R) (hi : q ≤ 1) : extendible q ↔ 1 ≤ 4*q :=
  ⟨necessary q, fun lo => ⟨witness q, witness_weights q lo hi, witness_marginals q⟩⟩

#print axioms cloner_isometry
#print axioms witness_marginals
#print axioms witness_trace
#print axioms asymmetric_marginals
#print axioms bell_cross
#print axioms plane_invariants
#print axioms bell_sos
#print axioms total_bell
#print axioms total_mass
#print axioms witness_weights
#print axioms bell_bound
#print axioms necessary
#print axioms monogamy
#print axioms fidelity_bound
#print axioms extension_iff

end Depolarizing.Cloner
