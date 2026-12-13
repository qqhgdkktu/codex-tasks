import Std

/- Selected exact algebra in "Four-cycles and irregular extensions".
   This file proves neither the computerized elimination nor the open problem. -/
namespace Irregular
set_option maxHeartbeats 6000000

def R4 (a b c d : Rat) : Rat :=
  2*(a^2+b^2+c^2+d^2) - (a+b+c+d)^2 - 4*a*b*c*d - 4

def R5 (a b c d e : Rat) : Rat :=
  (a+b+c+d+e-a*b*c*d*e)^2 -
    4*(1+a*b+a*c+a*d+a*e+b*c+b*d+b*e+c*d+c*e+d*e+
    a*b*c*d+a*b*c*e+a*b*d*e+a*c*d*e+b*c*d*e)

theorem triple_form (a b c u v : Rat) :
    R5 a b c u v =
    (a*b*c*u*v+2*a*b*c+a+b+c-u-v)^2 -
    4*(1+a*b)*(1+a*c)*(1+b*c)*(1+u*v) := by
  unfold R5
  grind only

theorem fourth_sum {a b c u v : Rat} (hu : R4 a b c u = 0)
    (hv : R4 a b c v = 0) (hn : u ≠ v) :
    u+v = 2*(a+b+c)+4*a*b*c := by
  unfold R4 at *
  have h : (u-v)*(u+v-2*(a+b+c)-4*a*b*c) = 0 := by grind
  rcases Rat.mul_eq_zero.mp h with h | h <;> grind

theorem two_swaps {a b c d u v : Rat} (h : c ≠ d)
    (hc : u+v = 2*(a+b+c)+4*a*b*c)
    (hd : u+v = 2*(a+b+d)+4*a*b*d) : 2*(1+a*b) = 1 := by
  have hh : (c-d)*(2*(1+a*b)-1) = 0 := by grind
  rcases Rat.mul_eq_zero.mp hh with k | k <;> grind

theorem zero_pair_four {a b : Rat} (hab : a*b = -1) (c d : Rat) :
    R4 a b c d = (a+b-c-d)^2 := by
  unfold R4
  grind

theorem zero_pair_five {a b : Rat} (hab : a*b = -1) (c d e : Rat) :
    R5 a b c d e = (a+b-c-d-e-c*d*e)^2 := by
  have hf : (1+a*b) = 0 := by grind
  rw [triple_form,hf]
  grind

theorem crossing {c d e f g s : Rat} (hd : d ≠ e)
    (h₁ : s = c+d+g+c*d*g) (h₂ : s = e+f+g+e*f*g)
    (h₃ : c+e = s) (h₄ : d+f = s) : 2+g*s = 0 := by
  have h : (d-e)*(2+g*s) = 0 := by grind
  rcases Rat.mul_eq_zero.mp h with h | h <;> grind

theorem star {d k w l m n : Rat}
    (h₁ : d^2*m = 2*d*l-1-2*d*k+4*w)
    (h₂ : d^2*n = l-2*k)
    (h₃ : m = k^2-4*w+2*d*n) :
    (d*k-1)^2 = 4*w*(1+d^2) := by
  grind

theorem square_discriminant {a b c x : Rat}
    (hx : a*x^2+b*x+c = 0) : b^2-4*a*c = (2*a*x+b)^2 := by
  grind

theorem unit_obstruction (x : Int) : (x*x) % 8 ≠ 5 := by
  have r : x%8 = 0 ∨ x%8 = 1 ∨ x%8 = 2 ∨ x%8 = 3 ∨ x%8 = 4 ∨
      x%8 = 5 ∨ x%8 = 6 ∨ x%8 = 7 := by omega
  rw [Int.mul_emod]
  rcases r with r|r|r|r|r|r|r|r <;> rw [r] <;> decide

/-- The factor linking opposite sides of a regular four-cycle. -/
theorem transfer {v w s r : Rat} (h : (v-1)*(w-1) = 2*(s+1)*r)
    (k : v*w = s*r^2) :
    (1+s*v)*(1+s*w) = (s+1)*(1-s*r)^2 := by
  grind

/-- The square on each cross pair, after multiplication by 4*K. -/
theorem cross_factor {v w h K : Rat} (hv : (v-1)^2*(w-1)^2=4*K*v*w) :
    4*K*(K+h*(v-1)*(w-1)+h^2*v*w) = (2*K+h*(v-1)*(w-1))^2 := by
  grind

/-- The rational polynomial implication at x = 0. No local field is formalized. -/
theorem reduced_cycle {x y s : Rat} (hs : s ≠ 0) (hx : x = 0)
    (he : s*(x-1)^2*(y-1)^2=4*x*y*(s+1)^2) : y = 1 := by
  have hh : s*((y-1)*(y-1)) = 0 := by grind
  simp only [Rat.mul_eq_zero] at hh
  grind

#print axioms transfer
#print axioms cross_factor
#print axioms reduced_cycle
#print axioms triple_form
#print axioms fourth_sum
#print axioms two_swaps
#print axioms zero_pair_four
#print axioms zero_pair_five
#print axioms crossing
#print axioms star
#print axioms square_discriminant
#print axioms unit_obstruction
end Irregular
