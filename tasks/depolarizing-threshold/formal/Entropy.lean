import Std

/-! Algebraic aggregation of entropy bounds for a matched lower spectrum.
At q=0.2085 use units of 10^(-243) for both mass and entropy. The pointwise
premises follow analytically from lower and upper scalar entropy inequalities.
The matching with eigenvalues, transcendental facts and the FLINT computation
are outside this formalization. See notes/spectrum.md. -/
namespace Depolarizing.Entropy
open Lean Grind Std

variable {R : Type} [CommRing R] [LE R] [LT R]
    [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

/-- True and certified lower masses, and their scaled entropy contributions. -/
structure Entry (R : Type) where
  actual : R
  lower : R
  entropy : R
  approx : R

def total (f : Entry R → R) : List (Entry R) → R
  | [] => 0
  | a :: xs => f a + total f xs

def valid : List (Entry R) → Prop
  | [] => True
  | a :: xs =>
    0 ≤ a.lower ∧ a.lower ≤ a.actual ∧
    -(2 * (a.actual-a.lower)) ≤ a.entropy-a.approx ∧
    a.entropy-a.approx ≤ 810 * (a.actual-a.lower) + 2 ∧ valid xs

/-- Each row includes the local slack 2, including rows padded by zeros. -/
theorem sum_bounds (xs : List (Entry R)) (h : valid xs) :
    -(2 * (total Entry.actual xs - total Entry.lower xs)) ≤
      total Entry.entropy xs - total Entry.approx xs ∧
    total Entry.entropy xs - total Entry.approx xs ≤
      810 * (total Entry.actual xs - total Entry.lower xs) + 2 * total (fun _ => 1) xs := by
  induction xs with
  | nil => simp [total] <;> grind
  | cons a xs ih =>
    have step := ih h.2.2.2.2
    have left := h.2.2.1
    have right := h.2.2.2.1
    simp only [total]
    grind

theorem single_error (xs : List (Entry R)) (h : valid xs)
    (dimension : total (fun _ => 1) xs ≤ 3902)
    (missing : total Entry.actual xs - total Entry.lower xs ≤ 300000) :
    -600000 ≤ total Entry.entropy xs - total Entry.approx xs ∧
    total Entry.entropy xs - total Entry.approx xs ≤ 243007804 := by
  have b := sum_bounds xs h
  grind

/-- Input bounds on the nominal entropy difference and two deficits
suffice for I_c > 7 × 10^(-227) bits. No entropy estimator is executed here. -/
theorem decoded_sign (b rb : List (Entry R)) (hb : valid b) (hr : valid rb)
    (dimB : total (fun _ => 1) b ≤ 3902)
    (dimRB : total (fun _ => 1) rb ≤ 3902)
    (defB : total Entry.actual b - total Entry.lower b ≤ 300000)
    (defRB : total Entry.actual rb - total Entry.lower rb ≤ 300000)
    (nominal : 71500000000000000 < total Entry.approx b - total Entry.approx rb) :
    70000000000000000 < total Entry.entropy b - total Entry.entropy rb := by
  have left := (single_error b hb dimB defB).1
  have right := (single_error rb hr dimRB defRB).2
  grind

/-- Scalar budgets for the tangent majorant and the outward 864-bit display. -/
theorem units :
    (10:Nat)^243 < 2^810 ∧
    (715:Nat) * 10^14 = 71500000000000000 ∧
    (7:Nat) * 10^16 = 70000000000000000 ∧
    (71522794000000000:Nat) - 518000000 > 71500000000000000 ∧
    (210000:Nat) < 300000 ∧
    2 * (1950 + 1) = (3902:Nat) := by
  decide +kernel

#print axioms sum_bounds
#print axioms single_error
#print axioms decoded_sign
#print axioms units
end Depolarizing.Entropy
