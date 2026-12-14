import Std

/-! Exact rational statements about Diophantine tuples.
No completeness of an external search is assumed in these theorems. -/
namespace Septuple
set_option maxHeartbeats 4000000

def Edge (a b : Rat) : Prop := ∃ r : Rat, 1 + a*b = r^2

def Tuple (xs : List Rat) : Prop :=
  0 ∉ xs ∧ xs.Nodup ∧ xs.Pairwise Edge

/-- This proposition is the question, not a theorem proved below. -/
def OpenProblem : Prop := ∃ xs : List Rat, xs.length = 7 ∧ Tuple xs

/-- Each row contains the roots for the entries strictly to its right. -/
def rowOK (x : Rat) : List Rat → List Rat → Bool
  | [], [] => true
  | y :: ys, r :: rs => decide (1+x*y = r^2) && rowOK x ys rs
  | _, _ => false

def certOK : List Rat → List (List Rat) → Bool
  | [], [] => true
  | x :: xs, rs :: rest => rowOK x xs rs && certOK xs rest
  | _, _ => false

theorem row_sound {x : Rat} {ys rs : List Rat} (h : rowOK x ys rs = true) :
    ∀ y ∈ ys, Edge x y := by
  induction ys generalizing rs with
  | nil => simp
  | cons y ys ih =>
    cases rs with
    | nil => simp [rowOK] at h
    | cons r rs =>
      simp only [rowOK, Bool.and_eq_true, decide_eq_true_eq] at h
      intro z hz
      rcases List.mem_cons.mp hz with rfl | hz
      · exact ⟨r,h.1⟩
      · exact ih h.2 z hz

theorem certificate_sound {xs : List Rat} {rows : List (List Rat)}
    (h : certOK xs rows = true) : xs.Pairwise Edge := by
  induction xs generalizing rows with
  | nil => exact .nil
  | cons x xs ih =>
    cases rows with
    | nil => simp [certOK] at h
    | cons r rows =>
      simp only [certOK, Bool.and_eq_true] at h
      exact .cons (row_sound h.1) (ih h.2)

/-- Source: rStation paper 75, equation (15). The first root is zero. -/
def antipodal : List Rat :=
  [4820/6713, -6713/4820, -12404587884/9588301885,
    3431235/6471332, 283285860/1002165649, -9747036/8089165]

def antiRoots : List (List Rat) :=
  [[0, 61625/231119, 7888/6713, 243049/221599, 2465/6713],
   [486098/290405, 493/964, 24650/31657, 1972/1205],
   [31213802/55699679, 6076225/7629337, 445498957/278498395],
   [237626/221599, 972196/1617833], [179945/221599], []]

theorem six_with_zero : antipodal.length = 6 ∧ Tuple antipodal ∧
    1 + (4820/6713:Rat)*(-6713/4820) = 0 := by
  refine ⟨rfl, ⟨?_, ?_, certificate_sound (rows := antiRoots) ?_⟩, ?_⟩ <;> decide +kernel

/-- First five entries of Gibbs's near miss (Dujella, section 5.2). -/
def coreFive : List Rat := [243/560, 1147/5040, 1100/63, 7820/567, 95/112]
def a : Rat := 38269/6480
def b : Rat := 196/45
def leftSix := coreFive ++ [a]
def rightSix := coreFive ++ [b]
def nearSeven := coreFive ++ [a,b]
def leftRoots : List (List Rat) :=
  [[587/560,41/14,37/14,131/112,151/80],
   [281/126,769/378,367/336,3307/2160],
   [2939/189,167/42,551/54], [449/126,1471/162], [353/144], []]
def rightRoots : List (List Rat) :=
  [[587/560,41/14,37/14,131/112,17/10],
   [281/126,769/378,367/336,127/90],
   [2939/189,167/42,79/9], [449/126,211/27], [13/6], []]

theorem twenty_edges : nearSeven.length = 7 ∧ 0 ∉ nearSeven ∧ nearSeven.Nodup ∧
    Tuple leftSix ∧ Tuple rightSix := by
  refine ⟨rfl, ?_, ?_, ⟨?_, ?_, certificate_sound (rows := leftRoots) ?_⟩,
    ⟨?_, ?_, certificate_sound (rows := rightRoots) ?_⟩⟩ <;> decide +kernel

theorem no_residue_five (n : Int) : (n*n) % 13 ≠ 5 := by
  have check : ∀ i : Fin 13, ((i.val : Int) * i.val) % 13 ≠ 5 := by decide +kernel
  let i : Fin 13 := ⟨(n%13).toNat, by omega⟩
  have eq : (i.val : Int) = n%13 := by simp [i]; omega
  rw [Int.mul_emod, ← eq]
  exact check i

theorem missing_edge : ¬ Edge a b := by
  rintro ⟨r, hr⟩
  have hnum : (1+a*b).num = 1948081 := by decide +kernel
  rw [hr, Rat.num_pow, Int.pow_succ, Int.pow_one] at hnum
  exact no_residue_five r.num (by rw [hnum]; decide)

theorem gibbs_not_tuple : ¬ Tuple nearSeven := by
  intro h
  have hp := h.2.2
  simp only [nearSeven, coreFive, List.cons_append, List.nil_append,
             List.pairwise_cons] at hp
  exact missing_edge (hp.2.2.2.2.2.1 b (by simp))

/-- If ab = cd = -1 then ac, bd and ad, bc are reciprocal pairs.
The product of all four cross radicands is a negative square. -/
theorem cross_identity (u v w t : Rat) (h : u*v = -1) (k : w*t = -1) :
    (1+u*w)*(1+v*t)*(1+u*t)*(1+v*w) = -((u-w)*(v-w)*t)^2 := by
  grind

/-- Two disjoint zero radicands are impossible. Only the two indicated
    inequalities are needed, since the four values normally are distinct. -/
theorem unique_zero_pair {u v w t : Rat} (h : u*v = -1) (k : w*t = -1)
    (hu : u ≠ w) (hv : v ≠ w)
    (e₁ : Edge u w) (e₂ : Edge v t) (e₃ : Edge u t) (e₄ : Edge v w) : False := by
  obtain ⟨r,hr⟩ := e₁
  obtain ⟨s,hs⟩ := e₂
  obtain ⟨p,hp⟩ := e₃
  obtain ⟨q,hq⟩ := e₄
  have square_nonneg (z : Rat) : 0 ≤ z^2 := by
    rcases Rat.nonneg_total z with hz | hz
    · exact Rat.pow_nonneg hz
    · have he : z^2 = (-z)^2 := by grind
      rw [he]
      exact Rat.pow_nonneg hz
  have hc := cross_identity u v w t h k
  rw [hr,hs,hp,hq] at hc
  have neg := Rat.mul_nonneg (Rat.mul_nonneg (Rat.mul_nonneg
    (square_nonneg r) (square_nonneg s)) (square_nonneg p)) (square_nonneg q)
  rw [hc] at neg
  have zero := Rat.nonneg_antisymm (square_nonneg ((u-w)*(v-w)*t)) neg
  rw [Rat.pow_succ, Rat.pow_one] at zero
  simp only [Rat.mul_eq_zero] at zero
  grind

/-- Regularity for a triple of extra entries with the two anchors 1,-1. -/
def Regular (x y z : Rat) : Prop := x+y+z+x*y*z = 0

/-- At most one regular third entry. This implication uses no height bound. -/
theorem regular_unique {x y z w : Rat} (hx : x ≠ 1) (hn : x ≠ -1)
    (hz : Regular x y z) (hw : Regular x y w) : z = w := by
  unfold Regular at *
  have hf : (1+x*y)*(z-w) = 0 := by grind
  rcases Rat.mul_eq_zero.mp hf with h | h
  · have hs : x+y = 0 := by grind
    have hh : (x-1)*(x+1) = 0 := by grind
    rcases Rat.mul_eq_zero.mp hh with h' | h' <;> grind
  · grind

/-- A fourth extra entry forces an irregular triangle sharing any chosen pair. -/
theorem irregular_required {x y z w : Rat} (hx : x ≠ 1) (hn : x ≠ -1)
    (hd : z ≠ w) : ¬ Regular x y z ∨ ¬ Regular x y w := by
  by_cases h : Regular x y z
  · exact Or.inr fun e => hd (regular_unique hx hn h e)
  · exact Or.inl h

#print axioms row_sound
#print axioms certificate_sound
#print axioms six_with_zero
#print axioms twenty_edges
#print axioms no_residue_five
#print axioms missing_edge
#print axioms gibbs_not_tuple
#print axioms cross_identity
#print axioms unique_zero_pair
#print axioms regular_unique
#print axioms irregular_required
end Septuple
