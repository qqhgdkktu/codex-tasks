import Std
/- Mikita Aharodni, 15 December 2026.
   The polynomial certificates used in the norm construction.
   The parameters stand for images in a common commutative ring.
   No number-field package or Selmer calculation is imported. -/
namespace Tower3457
set_option maxHeartbeats 900000
variable {R : Type} [Lean.Grind.CommRing R]

theorem equalNorm (x x' y y' : R) (h : x*x' = y*y') :
    (x+y)*(x+y') = x*(x+x'+y+y') := by
  grind only

theorem normProduct (r x y z w : R) :
    (x*z+r*y*w)^2-r*(x*w+y*z)^2 = (x^2-r*y^2)*(z^2-r*w^2) := by
  grind only

theorem congruence (a b x y p q h : R)
    (hx : x^2-a*y^2=h) (hp : p^2-b*q^2=h) :
    (h+x*p)^2-a*b*(y*q)^2 = h*(x+p)^2 := by
  have t : a*y^2 = x^2-h := by grind only
  have s : b*q^2 = p^2-h := by grind only
  have u : a*b*(y*q)^2=(x^2-h)*(p^2-h) := by rw [← t, ← s]; grind only
  rw [u]
  grind only

def block (v v' w w' : R) :=
  ((v+w)*(v+w'))*((v'+w)*(v'+w'))

theorem fourFactors (v v' w w' s : R) (hv : v*v'=s) (hw : w*w'=s) :
    block v v' w w' = s*(v+v'+w+w')^2 := by
  unfold block
  rw [equalNorm v v' w w' (hv.trans hw.symm),
      equalNorm v' v w w' (by grind only)]
  rw [← hv]
  grind only

theorem eightFactors (v v' w w' a a' b b' t t' z u : R)
    (hv : v*v'=z*t) (hw : w*w'=z*t) (ha : a*a'=z*t') (hb : b*b'=z*t')
    (hu : t*t'=u) :
    block v v' w w' * block a a' b b' =
      u*(z*((v+v'+w+w')*(a+a'+b+b')))^2 := by
  rw [fourFactors v v' w w' _ hv hw, fourFactors a a' b b' _ ha hb, ← hu]
  grind only

#print axioms equalNorm
#print axioms normProduct
#print axioms congruence
#print axioms fourFactors
#print axioms eightFactors
#check @eightFactors
end Tower3457
