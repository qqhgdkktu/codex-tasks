import Std

/- Selected algebraic identities and the integer arguments AFTER valuation.
   This file does not construct Q_3, formalize the classification of cones,
   or assert that a graph theorem has been fully formalized. -/
namespace Heptagon
set_option maxHeartbeats 6000000

def e₁ (a b c d : Rat) := a + b + c + d
def e₂ (a b c d : Rat) := a*b+a*c+a*d+b*c+b*d+c*d
def e₃ (a b c d : Rat) := a*b*c+a*b*d+a*c*d+b*c*d
def e₄ (a b c d : Rat) := a*b*c*d
def ct (a b c d : Rat) := (e₁ a b c d)^2-4*(1+e₂ a b c d+e₄ a b c d)
def half (a b c d : Rat) := e₁ a b c d*(1+e₄ a b c d)+2*e₃ a b c d
def lead (a b c d : Rat) := (1-e₄ a b c d)^2

theorem discriminant (a b c d : Rat) :
    (2*half a b c d)^2 - 4*lead a b c d*ct a b c d =
    16*(1+a*b)*(1+a*c)*(1+a*d)*(1+b*c)*(1+b*d)*(1+c*d) := by
  unfold half ct lead e₁ e₂ e₃ e₄
  grind only

theorem evaluate (a b c d : Rat) :
    lead a b c d+2*a*half a b c d+a^2*ct a b c d =
    ((1+a*b)*(1+a*c)+a*(d-a)*(1+b*c))^2 := by
  unfold half ct lead e₁ e₂ e₃ e₄
  grind only

theorem two_fifths (a b c d x y : Rat)
    (hs : lead a b c d*(x+y) = 2*half a b c d)
    (hp : lead a b c d*(x*y) = ct a b c d) :
    lead a b c d*(1+a*x)*(1+a*y) =
       ((1+a*b)*(1+a*c)+a*(d-a)*(1+b*c))^2 := by
  rw [← evaluate]
  grind

theorem distinct_roots {a b c x y : Rat}
    (hx : a*x^2-b*x+c = 0) (hy : a*y^2-b*y+c = 0) (ne : x ≠ y) :
    a*(x+y) = b ∧ a*(x*y) = c := by
  have p : (x-y)*(a*(x+y)-b) = 0 := by grind
  have h : a*(x+y) = b := by
    rcases Rat.mul_eq_zero.mp p with h|h
    · grind
    · grind
  exact ⟨h, by grind⟩

theorem r4_factor (a b c d : Rat) :
    ct a b c d = (a+b-c-d)^2-4*(1+a*b)*(1+c*d) := by
  unfold ct e₁ e₂ e₄
  grind only

theorem r4_extension (a b c d : Rat) :
    ct a b c d = d^2 - 2*(a+b+c+2*a*b*c)*d + (a+b+c)^2-4*(1+a*b+a*c+b*c) := by
  unfold ct e₁ e₂ e₄
  grind only

theorem common_pair {a b c d u : Rat}
    (p : d+u = 2*(a+b+c)+4*a*b*c)
    (q : c+u = 2*(a+b+d)+4*a*b*d) (ne : c ≠ d) :
    4*a*b = -3 := by
  have h : (c-d)*(4*a*b+3) = 0 := by grind
  rcases Rat.mul_eq_zero.mp h with k|k <;> grind

theorem red_rectangle {a b c d u v : Rat}
    (p : u+v = 2*(a+b+c)+4*a*b*c)
    (q : u+v = 2*(a+b+d)+4*a*b*d) (ne : c ≠ d) :
    2*a*b = -1 := by
  have h : (c-d)*(2*a*b+1) = 0 := by grind
  rcases Rat.mul_eq_zero.mp h with k|k <;> grind

/- v(a-b) normalized by the common valuation of a,b. The arguments x,y
   are valuations of their two radicands against one opposite entry. -/
def cut (x y d : Int) : Prop :=
  (x = y ∧ x < d) ∨ (x < y ∧ d = x) ∨ (y < x ∧ d = y)

theorem mixed (u v w x k : Int)
    (p : min u v = k) (q : min w x = k) (h : u+v+w+x = 4*k) :
    u = k ∧ v = k ∧ w = k ∧ x = k := by omega

theorem interior (s S e f a b : Int)
    (he : e > s) (hS : S > 0) (hf : s = S+f)
    (ha : cut s a f) (hb : cut s b f)
    (last : a+b = 2*(S+e)) : False := by
  unfold cut at *
  omega

theorem row_constant (a b c p q m : Int)
    (h : m = min a (min b c)) (hp : p > m) (hq : q > m)
    (t : cut a b p) (u : cut b c q) : a = m ∧ b = m ∧ c = m := by
  unfold cut at *
  omega

theorem inner_gaps (L s a b c d p q m : Int)
    (hL : L ≥ 0) (hs : s > 0)
    (h : m ≤ a ∧ m ≤ b ∧ m ≤ c ∧ m ≤ d)
    (hp : 2*p = L+s+a+b) (hq : 2*q = L+s+c+d) :
    p > m ∧ q > m := by omega

/- Endpoint case, row γ is constant m. The other row has entries a,b,c. -/
theorem end_case (m s L e p r a b c q : Int)
    (hL : L ≥ 0) (he : e > s)
    (hp : p > 0) (hr : r > 0)
    (hm : m ≤ a ∧ m ≤ b ∧ m ≤ c)
    (hq : q > m) (first : cut a b q)
    (hu : cut m s r) (ha : cut a s p) (hb : cut b s p) (hc : cut c s p)
    (left : 2*m+2*s = 4*min m s+2*L+2*p)
    (right : b+c+2*s = 4*min s b+2*L+2*r)
    (middle : 2*m+a+c = 4*min m a+2*L+2*e) : False := by
  unfold cut at *
  omega

def twice (a b c : Int) : Prop :=
  (a = b ∧ a ≤ c) ∨ (b = c ∧ b ≤ a) ∨ (c = a ∧ c ≤ b)

theorem separated (s h j a b c d e f : Int)
    (hs : h > s) (hj : j > s)
    (s1 : d+e = 2*s) (s2 : b+c = 2*s)
    (t1 : twice (2*a) (2*h) (2*s)) (t2 : twice (2*f) (2*j) (2*s))
    (t3 : twice (2*d) (2*h) (e+f)) (t4 : twice (2*c) (2*j) (a+b)) :
    a = s ∧ b = s ∧ c = s ∧ d = s ∧ e = s ∧ f = s := by
  unfold twice at *
  omega

theorem four_colours (a b c d : Int)
    (ab : a % 3 ≠ b % 3) (ac : a % 3 ≠ c % 3) (ad : a % 3 ≠ d % 3)
    (bc : b % 3 ≠ c % 3) (bd : b % 3 ≠ d % 3) (cd : c % 3 ≠ d % 3) :
    False := by omega

theorem switched (r s u x y uw : Int)
    (a : (2*r+u-4*x) % 9 = 0) (b : (2*s+u-4*y) % 9 = 0)
    (c : (2*s+u-4*x+uw) % 9 = 0) (d : (2*r+u-4*y+uw) % 9 = 0) :
    uw % 9 = 0 := by omega

theorem root_gap (L e m p s : Int)
    (hL : L ≥ 0) (he : e > s) (hm : m ≥ 0) (hp : p ≥ 0)
    (sm : m < s) (sp : p < s) (diff : L+e = max m p - min m p) : False := by
  omega

theorem pair_square (a b c : Rat) :
    (2*(a+b+c)+4*a*b*c)^2-4*((a+b+c)^2-4*(1+a*b+a*c+b*c)) =
        16*(1+a*b)*(1+a*c)*(1+b*c) := by
  grind only

end Heptagon

#check @Heptagon.discriminant
#print axioms Heptagon.discriminant
#check @Heptagon.evaluate
#print axioms Heptagon.evaluate
#check @Heptagon.two_fifths
#print axioms Heptagon.two_fifths
#check @Heptagon.distinct_roots
#print axioms Heptagon.distinct_roots
#check @Heptagon.r4_factor
#print axioms Heptagon.r4_factor
#check @Heptagon.r4_extension
#print axioms Heptagon.r4_extension
#check @Heptagon.common_pair
#print axioms Heptagon.common_pair
#check @Heptagon.red_rectangle
#print axioms Heptagon.red_rectangle
#check @Heptagon.mixed
#print axioms Heptagon.mixed
#check @Heptagon.interior
#print axioms Heptagon.interior
#check @Heptagon.row_constant
#print axioms Heptagon.row_constant
#check @Heptagon.inner_gaps
#print axioms Heptagon.inner_gaps
#check @Heptagon.end_case
#print axioms Heptagon.end_case
#check @Heptagon.separated
#print axioms Heptagon.separated
#check @Heptagon.four_colours
#print axioms Heptagon.four_colours
#check @Heptagon.switched
#print axioms Heptagon.switched
#check @Heptagon.root_gap
#print axioms Heptagon.root_gap
#check @Heptagon.pair_square
#print axioms Heptagon.pair_square
