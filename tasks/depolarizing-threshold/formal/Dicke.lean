import Std

/- Scalar checks for the finite Dicke transfer. The channel identity,
Taylor expansion, positivity, moment identities, spectral enclosures
and entropy continuity are mathematical inputs, not formalized here. -/
namespace Depolarizing.Dicke
open Lean Grind Std
set_option maxHeartbeats 2000000
set_option maxRecDepth 8192

/-- Scalar comparison for one variational test.
z is its expectation in the limiting vector, y in the mean displacement,
c the real cross term, d the full real inner product, r a norm bound.
p is the finite expectation. The last two inputs represent the flag. -/
theorem oneTest {R : Type} [CommRing R] [LE R] [LT R]
    [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]
    (z y c d r p flag0 flagM eta : R)
    (covariance : z + 2*c + y ≤ p) (quadratic : 0 ≤ y)
    (contraction : d - 2*c ≤ r) (tail : flag0 ≤ eta) (flag : 0 ≤ flagM) :
    (z + flag0) - (p + flagM) ≤ r - d + eta := by
  grind

theorem visibilities :
    1 - 4 * (209025/1000000 : Rat) / 3 = 7213/10000 ∧
    1 - 4 * (2085/10000 : Rat) / 3 = 361/500 ∧
    (7213/10000 : Rat) < 361/500 ∧ (24/25 : Rat)^2 * 800 = 18432/25 := by
  decide +kernel

theorem momentBounds :
    (832/1000 : Rat) + 1099/1000 * (80001/100) + 36403/100000 * 320000
      < (3426/10)^2 ∧
    (28/100 : Rat) + 35235/100000 * (80001/100) < 28217/100 ∧
    (3426/10 : Rat) + 28217/100 + 3/1000 < 6248/10 ∧
    (6248/10 : Rat) + 1/10^800 < 625 := by
  decide +kernel

theorem remainder :
    (5/10^5 : Rat) + 3/10^24 + 5/10^28 + 1/10^476 + 1/10^200 < 1/1000 ∧
    (5:Nat)^2101 * 2^10000 * 10^2400 < 3 * 5^10000 ∧
    (4:Nat)*10^600 < 2^2010 := by
  decide +kernel

theorem compactMoments :
    (832/1000 : Rat) + 1099/1000 * (55001/100) + 36403/100000 * 151250
      < 236^2 ∧
    (28/100 : Rat) + 35235/100000 * (55001/100) < 19408/100 ∧
    (236 : Rat) + 19408/100 + 3/1000 + 1/10^800 < 431 ∧
    (24/25 : Rat)^2 * 550 = 12672/25 := by
  decide +kernel

def Budget (M k j : Nat) (delta gap rate : Rat) : Prop :=
  10^100 ≤ M ∧ M ≤ 10^240 ∧ (M ≤ k * 2^j) ∧ 3*k < M ∧
  (j+4 : Rat)*k/M + gap < delta ∧ M*rate ≤ gap
instance (M k j : Nat) (delta gap rate : Rat) : Decidable (Budget M k j delta gap rate) := by
  unfold Budget
  infer_instance

theorem edgeLength :
    Budget (7*10^198) 625 652 (598573/10^199) (1/10^195) 0 := by
  decide +kernel
theorem edgeRate :
    Budget (14*10^198) 625 653 (598573/10^199) (3/10^194) (2/10^393) := by
  decide +kernel
theorem directLength :
    Budget (84*10^196) 625 649 (488319/10^198) (2/10^195) 0 := by
  decide +kernel
theorem directRate :
    Budget (17*10^197) 625 650 (488319/10^198) (247/10^195) (145/10^393) := by
  decide +kernel

theorem compactLength :
    Budget (42*10^138) 431 456 (480420/10^140) (8/10^137) 0 := by
  decide +kernel
theorem compactRate :
    Budget (84*10^138) 431 457 (480420/10^140) (2438/10^138) (29/10^276) := by
  decide +kernel

theorem baselineLength :
    Budget (10^232) 760 762 (715/10^229) (1/10^227) 0 ∧
    (832/1000 : Rat) + 1099/1000 * 961 + 36403/100000 * 461000 < 411^2 ∧
    (28/100 : Rat) + 35235/100000 * 961 < 339 ∧
    (411 : Rat) + 339 + 3/1000 + 1/10^800 < 760 := by
  decide +kernel

#print axioms baselineLength
#print axioms oneTest
#print axioms compactMoments
#print axioms compactLength
#print axioms compactRate
#print axioms visibilities
#print axioms momentBounds
#print axioms remainder
#print axioms edgeLength
#print axioms edgeRate
#print axioms directLength
#print axioms directRate
end Depolarizing.Dicke
