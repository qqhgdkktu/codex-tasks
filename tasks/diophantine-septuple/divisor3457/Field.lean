import Std

/- Mikita Aharodni, 16 December 2026.
   The dyadic contradiction for mask 127. The square-class hypotheses
   are supplied by the preceding descent and checked separately. -/

namespace Septuple.QuadraticField

def eval8 (A B C n b : Int) : Int := A*((n*n)%8) + B*((n*b)%8) + C*((b*b)%8)

theorem reduceEval (A B C n b : Int) :
    eval8 A B C n b % 8 = (A*(n*n) + B*(n*b) + C*(b*b)) % 8 := by
  have term (a r : Int) : (a*(r%8))%8 = (a*r)%8 := by
    rw [Int.mul_emod a (r%8), Int.emod_emod, Int.mul_emod a r]
  unfold eval8
  conv => lhs; rw [Int.add_emod, Int.add_emod (A*_) (B*_), term, term, term]
  conv => rhs; rw [Int.add_emod, Int.add_emod (A*_) (B*_)]

def oddProduct (u v : Int) : Prop :=
  u % 2 = 1 → v % 2 = 1 → (u*v) % 8 = 5

theorem square8 (x : Int) : (x*x) % 8 = 0 ∨ (x*x) % 8 = 1 ∨ (x*x) % 8 = 4 := by
  rw [Int.mul_emod]
  have h : x%8 = 0 ∨ x%8 = 1 ∨ x%8 = 2 ∨ x%8 = 3 ∨ x%8 = 4 ∨
      x%8 = 5 ∨ x%8 = 6 ∨ x%8 = 7 := by omega
  rcases h with h|h|h|h|h|h|h|h <;> rw [h] <;> decide

theorem forcesEven (x y : Int) (same : x % 8 = y % 8) (cond : oddProduct x y) :
    x % 2 = 0 := by
  apply Classical.byContradiction
  intro h
  have bad := cond (by omega) (by omega)
  have old := square8 y
  rw [Int.mul_emod, same] at bad
  rw [Int.mul_emod] at old
  omega

theorem mask127 (A B C t : Int)
    (primitive : ¬(A%2 = 0 ∧ B%2 = 0 ∧ C%2 = 0))
    (h16 : oddProduct
      (eval8 A B C (-181808800736923360) 103234096766200689)
      (eval8 A B C 16496323485300585792 29072855521122340205))
    (h24 : oddProduct
      (eval8 A B C (-55) 36)
      (eval8 A B C 1472041960599823717 3004892616524890580)) :
    B*B - 4*A*C ≠ 138625999*(t*t) := by
  change oddProduct (A*0+B*0+C*1) (A*0+B*0+C*1) at h16
  change oddProduct (A*1+B*4+C*0) (A*1+B*4+C*0) at h24
  have e16 := forcesEven _ _ rfl h16
  have e24 := forcesEven _ _ rfl h24
  have hA : A%2 = 0 := by omega
  have hC : C%2 = 0 := by omega
  have hB : B%2 = 1 := by omega
  have hsq : (B*B) % 8 = 1 := by
    have H := square8 B
    have odd : (B*B)%2=1 := by rw [Int.mul_emod, hB]; decide
    omega
  have hm : (4*A*C)%8 = 0 := by
    have h : (4*A)%8 = 0 := by omega
    rw [Int.mul_emod, h, Int.zero_mul]
    decide
  intro eq
  have h := congrArg (fun z : Int => z % 8) eq
  change (B*B - 4*A*C)%8 = (138625999*(t*t))%8 at h
  rw [Int.sub_emod, hsq, hm, Int.mul_emod] at h
  rcases square8 t with h0|h1|h4
  · rw [h0] at h; contradiction
  · rw [h1] at h; contradiction
  · rw [h4] at h; contradiction

#check @mask127
#print axioms reduceEval
#print axioms square8
#print axioms forcesEven
#print axioms mask127
end Septuple.QuadraticField
