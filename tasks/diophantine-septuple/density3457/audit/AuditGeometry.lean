import Std

/- Selected polynomial identities for the independent proof audit.
   Everything below is over the rationals. The group structure, divisibility
   of indices, local limits and quadratic-field descent are not formalized. -/
namespace AuditGeometry

def cubic (a b c x : Rat) := x^3+a*x^2+b*x+c

def F (x : Rat) := (x+2673)*(x-972)*(x-1100)

-- The two numerators in the product formula for (Q+S) and (Q-S).
theorem shiftProduct (x y : Rat) (hy : y^2 = F x) :
  4*((y-15876)^2-(x+1897)*(x-1296)^2)*
    ((y+15876)^2-(x+1897)*(x-1296)^2) =
    1296^2*(x+1056)*(4*x-3861)*(x-1296)^2 := by
  calc
    _ = 4*((y^2 + 15876^2 - (x+1897)*(x-1296)^2)^2
            - 4*15876^2*y^2) := by grind only
    _ = _ := by
      rw [hy]
      unfold F
      grind only

-- For R=(x,y) with tangent slope m, the abscissa of 2R is m^2-a-2*x.
theorem tangent (a b c x y m e : Rat) (he : cubic a b c e = 0)
    (hy : y^2 = cubic a b c x) (hm : 2*m*y = 3*x^2+2*a*x+b) :
    (y+m*(e-x))^2 = (x-e)^2*(m^2-a-2*x-e) := by
  have h : (y+m*(e-x))^2 - (x-e)^2*(m^2-a-2*x-e) =
      (y^2-cubic a b c x) + cubic a b c e +
        (2*m*y-(3*x^2+2*a*x+b))*(e-x) := by
    unfold cubic
    grind only
  rw [hy,he,hm] at h
  grind only

-- Secant through (0,y) and (u,y+m*u). The third abscissa is m^2-a-u.
theorem secant (a b c u y m e : Rat) (he : cubic a b c e = 0)
    (hy : y^2 = c) (hu : (y+m*u)^2 = cubic a b c u) (hne : u ≠ 0) :
    (y+m*e)^2 = (-e)*(u-e)*(m^2-a-u-e) := by
  have hm : 2*m*y-b+u*(m^2-a-u) = 0 := by
    have hz : (2*m*y-b+u*(m^2-a-u))*u =
        ((y+m*u)^2-cubic a b c u) - (y^2-c) := by
      unfold cubic
      grind only
    rw [hu,hy] at hz
    grind only
  have h : (y+m*e)^2 - (-e)*(u-e)*(m^2-a-u-e) =
      (y^2-c)+cubic a b c e+e*(2*m*y-b+u*(m^2-a-u)) := by
    unfold cubic
    grind only
  rw [he,hy,hm] at h
  grind only

-- After clearing denominators the square of the signed root has the
-- prescribed value. Its sign at several local places uses a separate limit.
theorem signedRoot (e x u q l L : Rat) (ht : l^2 = (x-e)^2*(u-e))
    (hs : L^2 = (-e)*(u-e)*(q-e)) :
    (L*(x-e))^2*(-e) = ((-e)*l)^2*(q-e) := by
  calc
    _ = L^2*(x-e)^2*(-e) := by grind only
    _ = (-e)^2*l^2*(q-e) := by rw [ht,hs]; grind only
    _ = _ := by grind only

#print axioms shiftProduct
#print axioms tangent
#print axioms secant
#print axioms signedRoot
end AuditGeometry
