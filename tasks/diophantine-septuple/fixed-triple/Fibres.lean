import Std
/- Mikita Aharodni, 15 December 2026.
   Auxiliary identities and bounds only. No surface or height theorem is imported.
   Polynomial identities use Rational coefficients or integral arithmetic. -/
namespace FixedTriple
set_option maxHeartbeats 600000

-- R5 in elementary symmetric coordinates s, k, c for the first three entries.
def reg (s k c d e : Rat) :=
  (s + d + e - c*d*e)^2 - 4*(1 + k + s*(d+e) + d*e + c*(d+e) + k*d*e)

theorem regularFormula (s k c d e : Rat) :
    reg s k c d e =
      (c*d*e + 2*c + s - d - e)^2 - 4*(1 + k + c*s + c^2)*(1+d*e) := by
  unfold reg
  grind only

theorem chord (s k c d e : Rat) :
    (c*s - c*d - c*e - (c*d)*(c*e))^2 -
      4*(c^2 + (c*d)*(c*e))*(k + c*d + c*e + 1) = c^2 * reg s k c d e := by
  unfold reg
  grind only

-- Duplication and translation by a 2-torsion point on the nodal branch model.
def f (r s x : Rat) := (x-r)*(x-s)*(x-1)
def g (r s : Rat) := (r-s)*(r-1)
def ell (r s x : Rat) := (x-r)^2 - g r s
theorem duplicate (r s x : Rat) :
    (3*x^2 - 2*(r+s+1)*x + (r*s+r+s))^2 +
      4*f r s x*(s+1-2*x) = (ell r s x)^2 := by
  unfold f ell g
  grind only

theorem slopeTwo (r s x : Rat) :
    x*(r*(ell r s x)^2 + 4*(g r s)*f r s x) - r*s*(ell r s x)^2 =
      (x-s)*(r*(ell r s x)^2 + 4*(g r s)*x*(x-r)*(x-1)) := by
  unfold f
  grind only

-- The exceptional factorisations h = 0,1,r of the quartic.
theorem rootZero (r s : Rat) (h : g r s = r*(r-1)) :
    s*(r-1) = 0 := by
  unfold g at h
  grind only

theorem rootOne (r u : Rat) (h : u = r^2) (k : r*(r^2-u) = u) :
    r = 0 := by
  grind only

theorem rootR (r s : Rat) (hr : r ≠ 0) (h : g r s = r*(2*r-1))
    (k : r^2 - g r s = g r s) : 3*r = 2 ∧ 3*s = 4 := by
  unfold g at h k
  have t : r*(3*r-2) = 0 := by grind only
  have z : 3*r-2 = 0 := by grind only
  constructor <;> grind only

-- Inputs are the absolute values of nonzero coprime coordinates.
theorem smallSlopes (a b : Nat) (ha : 1 ≤ a) (hb : 1 ≤ b)
    (prim : a ≠ 2 ∨ b ≠ 2) (bound : a*a + b*b ≤ 8) :
    (a = 1 ∧ b = 1) ∨ (a = 1 ∧ b = 2) ∨ (a = 2 ∧ b = 1) := by
  have ha' : a ≤ 2 := by
    apply Classical.byContradiction
    intro h
    have := Nat.mul_le_mul (show 3 ≤ a by omega) (show 3 ≤ a by omega)
    omega
  have hb' : b ≤ 2 := by
    apply Classical.byContradiction
    intro h
    have := Nat.mul_le_mul (show 3 ≤ b by omega) (show 3 ≤ b by omega)
    omega
  omega

theorem ramificationCost (d nodes count ram : Nat)
    (hc : count ≤ d + nodes) (hr : count + ram = 2*d) :
    d ≤ ram + nodes := by omega

theorem noTwoFibres (r s : Nat) (h : r+s ≤ 8) (u : 5 ≤ r) (v : 5 ≤ s) :
    False := by omega

theorem onTwoGraphs {α : Type} (x y z p q : α)
    (a : x = p ∨ x = q) (b : y = p ∨ y = q) (c : z = p ∨ z = q) :
    x = y ∨ x = z ∨ y = z := by grind

#print axioms regularFormula
#print axioms chord
#print axioms duplicate
#print axioms slopeTwo
#print axioms rootZero
#print axioms rootOne
#print axioms rootR
#print axioms smallSlopes
#print axioms ramificationCost
#print axioms noTwoFibres
#print axioms onTwoGraphs
end FixedTriple
