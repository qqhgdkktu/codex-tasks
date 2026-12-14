import Std

/- Mikita Aharodni, 14 December 2026.
   Algebra over Rat and integer consequences of the supplied counts only.
   The geometric identities over function fields, the local signs themselves
   and the Selmer comparison maps are not formalized here. -/
namespace Mixed3457

theorem discriminant (b c w x : Rat) (h : x^2 = w^2-b*w+c) :
    (b-2*w+2*x)*(b-2*w-2*x) = b^2-4*c := by
  grind only

theorem twoRoots (b c w z x y : Rat)
    (hx : x^2 = w^2-b*w+c) (hy : y^2 = z^2-b*z+c) :
    (x+y-(w-z))*(x-y-(w-z)) = -(w-z)*(b-2*w+2*x) := by
  grind only

theorem signChange (b c w z x y : Rat)
    (hx : x^2 = w^2-b*w+c) (hy : y^2 = z^2-b*z+c) :
    (x+y-(w-z))*(-x+y-(w-z)) = (w-z)*(b-2*z-2*y) := by
  grind only

theorem aggregateParity :
    ((32+1)+(30+36+44+44)+(39+38+33+35)) % 2 = 0 := by
  decide +kernel

theorem exponents (a b c : Nat)
    (h : 3*a+2*b+c = 13) (h2 : 2*a+b = 6) (h4 : a = 3) :
    a = 3 ∧ b = 0 ∧ c = 4 := by
  omega

theorem ceiling (p : Nat) (hp : 9730 ≤ p) :
    98^2*p < (p-63)^2 := by
  have hh : 98^2*p + (p*(p-9730)+3969) = (p-63)^2 := by
    have h1 : p-9730+9730 = p := by omega
    have h2 : p-63 = p-9730+9667 := by omega
    rw [h2]
    generalize p-9730 = t at *
    subst p
    grind only
  omega

#print axioms discriminant
#print axioms twoRoots
#print axioms signChange
#print axioms aggregateParity
#print axioms exponents
#print axioms ceiling
end Mixed3457
