import Std

/- Mikita Aharodni, 13 December 2026.
   Auxiliary identities and discrete consequences of the local argument.
   No axioms for the external edge bounds are introduced. This file does
   not assert any unformalized classification as a Lean theorem. -/
namespace CommonTriple
set_option maxHeartbeats 6000000

def e₁ (a b c d : Rat) := a+b+c+d
def e₂ (a b c d : Rat) := a*b+a*c+a*d+b*c+b*d+c*d
def e₃ (a b c d : Rat) := a*b*c+a*b*d+a*c*d+b*c*d
def e₄ (a b c d : Rat) := a*b*c*d
def reg (a b c d : Rat) := (e₁ a b c d)^2 - 4*(1+e₂ a b c d+e₄ a b c d)
def half (a b c d : Rat) := e₁ a b c d*(1+e₄ a b c d)+2*e₃ a b c d

theorem fifth_expansion (a b c d z : Rat) :
    (e₁ a b c d + z - e₄ a b c d*z)^2 -
        4*(1+e₂ a b c d + z*e₁ a b c d + e₄ a b c d+z*e₃ a b c d) =
    reg a b c d + (1-e₄ a b c d)^2*z^2-2*half a b c d*z := by
  unfold reg half
  grind only

theorem discriminant (a b c d : Rat) :
    (2*half a b c d)^2 - 4*(1-e₄ a b c d)^2*reg a b c d =
       16*(1+a*b)*(1+a*c)*(1+a*d)*(1+b*c)*(1+b*d)*(1+c*d) := by
  unfold half reg e₁ e₂ e₃ e₄
  grind only

theorem reciprocal (a b c d x y : Rat)
    (hs : (1-e₄ a b c d)^2*(x+y) = 2*half a b c d)
    (hp : (1-e₄ a b c d)^2*(x*y) = reg a b c d) :
    (1-e₄ a b c d)^2*(1+a*x)*(1+a*y) =
       ((1+a*b)*(1+a*c)+a*(d-a)*(1+b*c))^2 := by
  have eval : (1-e₄ a b c d)^2+2*a*half a b c d+a^2*reg a b c d =
       ((1+a*b)*(1+a*c)+a*(d-a)*(1+b*c))^2 := by
    unfold half reg e₁ e₂ e₃ e₄
    grind only
  rw [← eval]
  grind

theorem fourth_difference (a b c d : Rat) :
    reg a b c d = ((a-c)+(b-d))^2-4*(1+a*b)*(1+c*d) := by
  unfold reg e₁ e₂ e₄
  grind only

theorem leading_matching (a b c d : Rat) :
    1-a*b*c*d = (1+a*b)-a*b*(1+c*d) := by grind only

theorem residual_formula (r s l q Z : Int) :
    ((s-l)^2+2*(s+l)+2*q*Z*(s+l)) -
      (r^2+2*r+2*q*Z*r) - (r-2*l+2+2*q*Z) =
    3-r^2+s^2+(l-1)^2-2*s*(l-1)+6*(l-1)-3*r+2*q*Z*(s+l-r-1) := by
  grind only

theorem residual_substitution (R S L H Z : Int) :
    3-(3*R)^2+(3*S)^2+(3*L)^2-2*(3*S)*(3*L)+6*(3*L)-3*(3*R)
      +2*(3*H)*Z*(3*S+3*L-3*R) =
    3+9*(-R^2+S^2+L^2-2*S*L+2*L-R+2*H*Z*(S+L-R)) := by
  grind only

theorem impossible_residue (n : Int) : (3+9*n)%9 ≠ 0 := by omega

theorem three_poles (r s w : Int)
    (u : (r-s)%3=0) (v : (w-2*r)%3=0)
    (h : (w+2*r)%3=0 ∨ (w+2*s)%3=0 ∨ (w-2*(s-r))%3=0) : r%3=0 := by omega

theorem four_residues (a b c d : Int)
    (ab : a%3 ≠ b%3) (ac : a%3 ≠ c%3) (ad : a%3 ≠ d%3)
    (bc : b%3 ≠ c%3) (bd : b%3 ≠ d%3) (cd : c%3 ≠ d%3) :
    False := by omega

def u (a b t : Rat) := b-a*t^2
def v (a b t : Rat) := 4*t*(1-t)*(a*t-b)

theorem slope_left (a b t : Rat) :
    (u a b t + 2*(a*t-b))^2 = (u a b t)^2+a*v a b t := by
  unfold u v
  grind only

theorem slope_right (a b t : Rat) :
    (u a b t + 2*t*(a*t-b))^2 = (u a b t)^2+b*v a b t := by
  unfold u v
  grind only

theorem curve_projection (a b c z r s h : Rat)
    (hr : r^2=1+a*z) (hs : s^2=1+b*z) (hh : h^2=1+c*z) :
    (a*b*c*r*s*h)^2 =
       (a*b*c*z+b*c)*(a*b*c*z+c*a)*(a*b*c*z+a*b) := by
  have p : (a*b*c*r*s*h)^2 = (a*b*c)^2*r^2*s^2*h^2 := by grind only
  rw [p,hr,hs,hh]
  grind only

theorem local_four (a b c x : Rat) :
    reg a b c x =
      (a+b+c+2*a*b*c-x)^2 - 4*(1+a*b)*(1+a*c)*(1+b*c) := by
   unfold reg e₁ e₂ e₄
   grind only

theorem local_five (a b c x y : Rat) :
    reg a b c x + (1-e₄ a b c x)^2*y^2-2*half a b c x*y =
      (a+b+c+2*a*b*c-x-y+a*b*c*x*y)^2 -
        4*(1+a*b)*(1+a*c)*(1+b*c)*(1+x*y) := by
   unfold reg half e₁ e₂ e₃ e₄
   grind only

end CommonTriple

#check CommonTriple.fifth_expansion
#print axioms CommonTriple.fifth_expansion

#check CommonTriple.discriminant
#print axioms CommonTriple.discriminant

#check CommonTriple.reciprocal
#print axioms CommonTriple.reciprocal

#check CommonTriple.fourth_difference
#print axioms CommonTriple.fourth_difference

#check CommonTriple.leading_matching
#print axioms CommonTriple.leading_matching

#check CommonTriple.residual_formula
#print axioms CommonTriple.residual_formula

#check CommonTriple.residual_substitution
#print axioms CommonTriple.residual_substitution

#check CommonTriple.impossible_residue
#print axioms CommonTriple.impossible_residue

#check CommonTriple.three_poles
#print axioms CommonTriple.three_poles

#check CommonTriple.four_residues
#print axioms CommonTriple.four_residues

#check CommonTriple.slope_left
#print axioms CommonTriple.slope_left

#check CommonTriple.slope_right
#print axioms CommonTriple.slope_right

#check CommonTriple.curve_projection
#print axioms CommonTriple.curve_projection

#check CommonTriple.local_four
#print axioms CommonTriple.local_four
#check CommonTriple.local_five
#print axioms CommonTriple.local_five
