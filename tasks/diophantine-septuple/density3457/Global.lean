import Std

/- Mikita Aharodni, 15 December 2026. Polynomial checks and a finite count.
   These statements do not formalize Galois theory or the elliptic group law. -/
namespace Denominator

def cubic (x : Int) := (x+2673)*(x-972)*(x-1100)

theorem flex (x : Int) :
    cubic x - (67*x-70956)^2 = (x-1296)^3 := by
  unfold cubic
  grind only

-- A line of ordinate (67+u)*X - 70956 + v cuts the cubic at three roots.
-- This is the symmetric expression for the product of u*X+v there.
theorem lineProduct (u v : Int) :
    -u^3*(2857971600-(v-70956)^2)
      + u^2*v*(-4469256-2*(67+u)*(v-70956))
      - u*v^2*(601-(67+u)^2) + v^3 = (1296*u+v)^3 := by
  grind only

theorem formalShift (x y : Int) (h : y^2 = cubic x) :
    (y-53460)^2 - (x+601)*x^2 =
      -4469256*x + 2*53460^2 - 2*53460*y := by
  unfold cubic at h
  grind only

theorem halvingIdentity (x u v w : Int) :
    (x+u^2)*(x+v^2)*(x+w^2) - (u*v*w-(u+v+w)*x)^2 =
       x*(x-(u*v+u*w+v*w))^2 := by
  grind only

-- Ordered columns in the two-dimensional vector space over F_2.
def size (a b : Nat) : Nat :=
  if a = 0 ∧ b = 0 then 1 else if a = b ∨ a = 0 ∨ b = 0 then 2 else 4

theorem matrixCount :
    ((List.range 4).map (fun a =>
       ((List.range 4).map (fun b => size a b)).sum)).sum = 43 := by
  decide +kernel

#print axioms flex
#print axioms lineProduct
#print axioms formalShift
#print axioms halvingIdentity
#print axioms matrixCount
end Denominator
