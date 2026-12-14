import Std

/- Selected exact parts of "Regular Quintuples in Rational Diophantine
   Septuples". The resultants and the elliptic-curve group theory are
   outside this Lean file. -/
namespace Septuple
set_option maxHeartbeats 6000000

def starD (a b c : Rat) : Rat :=
  (a*b*c)^2*((a+b+c)^2 - 4*(a*b+b*c+c*a)-12) -
  6*a*b*c*(a+b+c)-4*(a*b+b*c+c*a)-3

theorem star_comparison {d k pi l m n : Rat}
    (h₁ : d^2*m = 2*d*l-1-2*d*k+4*pi)
    (h₂ : d^2*n = l-2*k) (h₃ : m = k^2-4*pi+2*d*n) :
    (d*k-1)^2 = 4*pi*(1+d^2) := by
  grind

theorem star_expansion (a b c : Rat) :
    starD a b c =
    (a*b*c*(2*a*b*c+a+b+c)-1)^2 -
        4*(1+a*b)*(1+a*c)*(1+b*c)*(1+(a*b*c)^2) := by
  unfold starD
  grind only

theorem star_factor (a b c : Rat) :
    starD a b c =
    ((1+a*b)*(1+a*c)-(1+b*c)*((1+a*b)+(1+a*c)))^2 -
      4*(1+a*b)*(1+a*c)*(1+b*c)^2 := by
  unfold starD
  grind only

theorem coordinate_X {p d h X : Rat}
    (a : h = -1-p*d) (b : X = p*(1+(1+p)*(p*d^2+2*d))) :
    X = (1+p)*h^2-1 := by
  grind

theorem coordinate_Q {p h u X q : Rat}
    (hX : X = (1+p)*h^2-1)
    (hq : X*q = 1+(1+p)*(2*h*u+u^2)) :
    X*(1+q) = (1+p)*(h+u)^2 := by
  grind

theorem third_neighbour {s t a f x y : Rat}
    (hs : x+y=s) (hv : y+f+t=2*(a+x)) :
    (s+f+t-2*a)^2-3*s*(s+f+t-2*a)+9*x*y=0 := by
  grind

theorem two_rows {m n p s : Rat} (h : m ≠ 0)
    (d : s^2-4*m*p ≠ 0) (h₁ : n^2*s-2*n*m=0) (h₂ : n^2*p-m=0) :
    False := by
  have hn : n ≠ 0 := by intro e; grind
  have g : n*(n*s-2*m)=0 := by grind
  rcases Rat.mul_eq_zero.mp g with e|e
  · exact hn e
  have g' : n*(n*(s^2-4*m*p))=0 := by grind
  rcases Rat.mul_eq_zero.mp g' with k|k
  · exact hn k
  rcases Rat.mul_eq_zero.mp k with r|r
  · exact hn r
  · exact d r

def cross (c e g a r t : Rat) : Rat := c+e*r+g*t+a*r*t

theorem norm_identity (c e g a r t : Rat) :
    cross c e g a r t * cross c e g a (-r) t *
      cross c e g a r (-t) * cross c e g a (-r) (-t) =
    (c^2+a^2*r^2*t^2-e^2*r^2-g^2*t^2)^2 -
      4*(c*a-e*g)^2*r^2*t^2 := by
  unfold cross
  grind only

theorem opposite_cross {c e g a r t : Rat}
    (p : cross c e g a r t = 0)
    (q : cross c e g a (-r) (-t) = 0) :
    c*g-a*e*r^2=0 := by
  unfold cross at *
  grind

theorem sextic_factor (x : Rat) :
    x^6-6*x^5+85*x^4-324*x^3+468*x^2-288*x+64 =
    (x-1)*(x-2)*(x^4-3*x^3+74*x^2-96*x+32) := by
  grind only

theorem first_elliptic (v : Rat) :
    (v-1)^2*(16*v^4-79*v^3+130*v^2-79*v+16) =
    (v-1)^2*(16*(v-1)^4-15*v*(v-1)^2+4*v^2) := by
  grind only

def auxiliary (r s : Rat) : Rat :=
  r^3*s^3-r^3*s+8*r^2*s^2-r*s^3+33*r*s+24

theorem square_nonnegative (x : Rat) : 0 ≤ x*x := by
  rcases Rat.le_total (a:=0) (b:=x) with h|h
  · exact Rat.mul_nonneg h h
  · have g : 0 ≤ -x := by grind
    have e := Rat.mul_nonneg g g
    grind

theorem no_diagonal (r : Rat) : auxiliary r r ≠ 0 := by
  unfold auxiliary
  have h1 : 0 ≤ r*r := square_nonnegative _
  have h2 : 0 ≤ (r*r)*(r*r) := square_nonnegative _
  have h3 : 0 ≤ (r*r*r)*(r*r*r) := square_nonnegative _
  grind

theorem second_discriminant {l k : Rat}
    (hq : l*(l^2-1)*k^2-3*(l^2-1)*k+24*l^3=0) :
    (2*l*(l^2-1)*k-3*(l^2-1))^2 = -3*(l^2-1)*(32*l^4-3*l^2+3) := by
  grind

theorem second_elliptic {l d : Rat}
    (hd : d^2= -3*(l^2-1)*(32*l^4-3*l^2+3)) :
    81*d^2 = (9*(1-l^2))^3 + 9*l^2*(9*(1-l^2))^2 +
      864*l^4*(9*(1-l^2)) := by
  grind

theorem third_division (x : Rat) :
    3*x^4+36*x^3+6*864*x^2-864^2 =
    3*(x+12)*(x^3+1728*x-20736) := by
  grind only

theorem missing_edges_bound {m s i : Int}
    (h : i = 35-5*m+s) (hd : s ≥ 2*m-7) (hm : m ≤ 6) :
    i ≥ 10 := by omega

/-- The nonzero residue count in an integral Vieta window at 3. -/
theorem integral_window (x y n : Int)
    (hx : -1 ≤ x ∧ x ≤ 1) (hy : -1 ≤ y ∧ y ≤ 1)
    (cases :
       (n = 0 ∧ (x*y+1) % 3 = 0) ∨
       (n = 1 ∧ (x*y) % 3 = 0 ∧ (x+y) % 3 ≠ 0) ∨
       (n = 2 ∧ (x*y) % 3 = 0 ∧ (x+y) % 3 = 0)) :
    x*x+y*y+n = 2 := by
  have ex : x = -1 ∨ x = 0 ∨ x = 1 := by omega
  have ey : y = -1 ∨ y = 0 ∨ y = 1 := by omega
  rcases ex with h|h|h <;> rcases ey with k|k|k <;>
    subst x <;> subst y <;> omega

end Septuple
#check @Septuple.star_comparison
#print axioms Septuple.star_comparison
#check @Septuple.star_expansion
#print axioms Septuple.star_expansion
#check @Septuple.star_factor
#print axioms Septuple.star_factor
#check @Septuple.coordinate_X
#print axioms Septuple.coordinate_X
#check @Septuple.coordinate_Q
#print axioms Septuple.coordinate_Q
#check @Septuple.third_neighbour
#print axioms Septuple.third_neighbour
#check @Septuple.two_rows
#print axioms Septuple.two_rows
#check @Septuple.norm_identity
#print axioms Septuple.norm_identity
#check @Septuple.opposite_cross
#print axioms Septuple.opposite_cross
#check @Septuple.sextic_factor
#print axioms Septuple.sextic_factor
#check @Septuple.first_elliptic
#print axioms Septuple.first_elliptic
#check @Septuple.square_nonnegative
#print axioms Septuple.square_nonnegative
#check @Septuple.no_diagonal
#print axioms Septuple.no_diagonal
#check @Septuple.second_discriminant
#print axioms Septuple.second_discriminant
#check @Septuple.second_elliptic
#print axioms Septuple.second_elliptic
#check @Septuple.third_division
#print axioms Septuple.third_division
#check @Septuple.missing_edges_bound
#print axioms Septuple.missing_edges_bound
#check @Septuple.integral_window
#print axioms Septuple.integral_window
