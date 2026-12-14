import Std

/-! Arithmetic of the direct finite-block transfer. The entropy inequalities,
the spectral enclosure and the channel coding theorem are external premises.
The first theorem applies in any linearly ordered commutative ring. -/
namespace Depolarizing.Rate
open Lean Grind Std

theorem transfer {R : Type} [CommRing R] [LE R] [LT R]
    [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]
    (M lower error rate decoded finite block capacity : R)
    (positive : 0 < M)
    (spectral : lower < decoded)
    (continuity : decoded - finite ≤ error)
    (processing : finite ≤ block)
    (coding : block ≤ M * capacity)
    (budget : M * rate + error ≤ lower) : rate < capacity := by
  apply Classical.byContradiction
  intro h
  have cmp : capacity ≤ rate := by grind
  have aux := OrderedRing.mul_le_mul_of_nonneg_left cmp (show 0 ≤ M by grind)
  grind

/-- Sufficient inequalities for the center of the Taylor rectangle. -/
def rectangle (q : Rat) : Prop :=
  let t := 1 - 4*q/3
  let r := (1-t)/(1+t)
  69/100 < t-3/100 ∧ t+3/100 < 76/100 ∧
  13/100 < r-3/100 ∧ r+3/100 < 20/100

instance (q : Rat) : Decidable (rectangle q) := by
  unfold rectangle
  dsimp
  infer_instance

theorem centers :
    rectangle (259/1250) ∧ rectangle (521/2500) ∧ rectangle (417/2000) ∧
    rectangle (41670001/200000000) := by
  decide +kernel

/-- Derivative, hypergeometric and trace-norm constants. -/
theorem error_constants :
    (2100:Nat)^2 * 100 < 2 * 8 * 30000000 ∧
    2 + 2100 * (3+8) < (2:Nat) * 12000 ∧
    4 + 2100 * (12+60) < (2:Nat) * 100000 ∧
    2 * (4 * 12000^2 + 2 * 100000) < (2:Nat) * 10^9 ∧
    10^9 + 3 * 10^9 + 2 < (10:Nat)^10 ∧
    2 * (1950+1) < (2:Nat)^12 := by
  decide +kernel

-- M=10^109, trace distance <= 10^(-99), decoded information > 6e-96.
theorem rate2072 :
    1 - 4 * (259/1250 : Rat) / 3 = 1357/1875 ∧
    (10:Rat)^109 * (5/10^205) + 2*(12+4*99+2)/10^99 < 6/10^96 := by
  decide +kernel

-- M=10^203, trace distance <= 10^(-193), decoded information > 6e-189.
theorem rate2084 :
    1 - 4 * (521/2500 : Rat) / 3 = 1354/1875 ∧
    (10:Rat)^203 * (5/10^392) + 2*(12+4*193+2)/10^193 < 6/10^189 := by
  decide +kernel

-- M=10^240, trace distance <= 10^(-230), decoded information > 7e-227.
theorem rate2085 :
    1 - 4 * (417/2000 : Rat) / 3 = 361/500 ∧
    (1 - 361/500 : Rat) / (1 + 361/500) = 139/861 ∧
    (10:Rat)^240 * (5/10^467) + 2*(12+4*230+2)/10^230 < 7/10^227 := by
  decide +kernel

#print axioms transfer
#print axioms centers
#print axioms error_constants
#print axioms rate2072
#print axioms rate2084
#print axioms rate2085
end Depolarizing.Rate
