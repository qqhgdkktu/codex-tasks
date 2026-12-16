import Std
/- The arithmetic end of the height comparison. Input numbers are supplied by
   the finite certificates, and the p-adic implications are in the paper. -/
namespace S3457.Quadratic

-- All coefficients represent normalized logarithms in the common basis.
theorem solveJ (a b : Nat)
    (ha : a < 83) (hb : b < 83)
    (h₁ : (62*a + 34*b) % 83 = 1)
    (h₂ : (50*a + 31*b) % 83 = 0) : a = 5 ∧ b = 8 := by
  have inv₁ : (5 * ((62*a + 34*b) % 83) + 32 * ((50*a + 31*b) % 83)) % 83 = a := by
    omega
  have inv₂ : (8 * ((62*a + 34*b) % 83) + 10 * ((50*a + 31*b) % 83)) % 83 = b := by
    omega
  rw [h₁, h₂] at inv₁ inv₂
  exact ⟨inv₁.symm,inv₂.symm⟩
end S3457.Quadratic

namespace S3457.Quadratic

theorem solveE (c : Nat) (hc : c < 83)
    (h : (76*c) % 83 = 1) : c = 71 := by
  have inv : (71 * ((76*c) % 83)) % 83 = c := by omega
  rw [h] at inv
  exact inv.symm

-- H(D0)/p=3, H(D1)/p=0, H(D0+D1)/p=79, H(P)/p=1.
-- The two local derivatives are both 27. Equality has been rearranged
-- to avoid signed subtraction in Nat.
theorem slopeObstruction (a b c : Nat)
    (ha : a < 83) (hb : b < 83) (hc : c < 83)
    (h₁ : (62*a + 34*b) % 83 = 1)
    (h₂ : (50*a + 31*b) % 83 = 0)
    (h₃ : (76*c) % 83 = 1)
    (equal : (2*a*3 + b*(79-3-0) + 2*27) % 83 = (4*c*1 + 27) % 83) : False := by
  obtain ⟨rfl,rfl⟩ := solveJ a b ha hb h₁ h₂
  have := solveE c hc h₃
  subst c
  revert equal
  decide

theorem nonzeroDifference :
    (2*5*3 + 8*(79-3-0) + 2*27 + 4*83 - (4*71*1 + 27)) % 83 = 49 ∧
    49 % 83 ≠ 0 := by decide

#print axioms slopeObstruction
#print axioms nonzeroDifference
#check slopeObstruction
end S3457.Quadratic
