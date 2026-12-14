import Std

/- Mikita Aharodni, 14 December 2026.
   Algebraic steps in the three-qubit cover. The channel representation,
   the reduction to an ordered tuple, and the computation of matrix
   entries and residuals are external. -/
namespace Depolarizing.Cover
open Lean Grind Std

set_option maxHeartbeats 1000000

section Ring
variable {K : Type} [CommRing K]

/-- At the pole only the cross term and the second-order terms vary. -/
theorem pole_identity (R r c P P' Q Q' G : K) (hc : c * R = r) :
    P + r^2 * P' + 4*r*G + Q + r^2 * Q' =
    (c^2 * (P + R^2 * P') + 4*c*R*G + Q) + (1 - c^2)*P + r^2 * Q' := by
  rw [← hc]
  grind

/-- Squared local Bloch coefficients. The other sites permute s,t,u. -/
theorem bloch_squares (s t u d : K) :
    let E := 16*s*t*u*d
    let Δ := (s-t-u-d)*(s+t+u-d)*(s+t-u+d)*(s-t+u+d)
    (2*(t*u+s*d))^2 = (2*(t*u-s*d))^2 + E ∧
    (t^2+u^2-s^2-d^2)^2 = (2*(t*u-s*d))^2 + E + Δ := by
  dsimp
  grind

/-- Homogeneous quadratic Bézier coordinates with common denominator
(b-a)²(1+s²). The middle control point is the tangent intersection. -/
theorem arc_coordinates (a s b : K) :
    let l := (b-s)^2
    let m := 2*(b-s)*(s-a)
    let r := (s-a)^2
    l*(1+a*a) + m*(1+a*b) + r*(1+b*b) = (b-a)^2*(1+s*s) ∧
    l*(1-a*a) + m*(1-a*b) + r*(1-b*b) = (b-a)^2*(1-s*s) ∧
    l*(a+a) + m*(a+b) + r*(b+b) = (b-a)^2*(s+s) := by
  dsimp
  grind

variable [LE K] [LT K] [LawfulOrderLT K] [IsLinearOrder K] [OrderedRing K]

/-- A signed Hadamard transform, with the factor 1/2 omitted.
The last coordinate is replaced by its absolute value. -/
theorem chamber [DecidableLE K] (a b c d : K)
    (hab : b ≤ a) (hbc : c ≤ b) (hcd : d ≤ c) (hd : 0 ≤ d)
    (ha : a ≤ b+c+d) :
    let A := a+b+c+d
    let B := a+b-c-d
    let C := a-b+c-d
    let D := a-b-c+d
    let e := if 0 ≤ D then D else -D
    B+C+e ≤ A ∧ C ≤ B ∧ e ≤ C ∧ 0 ≤ e := by
  dsimp
  split <;> grind

/-- Nonnegative weights on the rays (1,0,0,0), (1,1,0,0), (2,1,1,0),
(3,1,1,1). Each ray can be scaled to have first coordinate one. -/
theorem chamber_rays (a b c d : K) (ha : b+c+d ≤ a) (hb : c ≤ b)
    (hc : d ≤ c) (hd : 0 ≤ d) :
    ∃ u v w z : K, 0 ≤ u ∧ 0 ≤ v ∧ 0 ≤ w ∧ 0 ≤ z ∧
    a = u+v+2*w+3*z ∧ b = v+w+z ∧ c = w+z ∧ d = z := by
  refine ⟨a-b-c-d, b-c, c-d, d, ?_⟩
  grind

/-- Every point of a simplex belongs to a child after bisecting any edge.
The other weights and coordinates are unchanged. -/
theorem bisect (u v : K) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    (0 ≤ u-v ∧ 0 ≤ 2*v ∧ (u-v)+2*v = u+v ∧
      ∀ x y m : K, 2*m = x+y → u*x+v*y = (u-v)*x+2*v*m) ∨
    (0 ≤ v-u ∧ 0 ≤ 2*u ∧ (v-u)+2*u = u+v ∧
      ∀ x y m : K, 2*m = x+y → u*x+v*y = (v-u)*y+2*u*m) := by
  by_cases h : v ≤ u
  · left
    refine ⟨by grind, by grind, by grind, ?_⟩
    intro x y m hm
    grind
  · right
    refine ⟨by grind, by grind, by grind, ?_⟩
    intro x y m hm
    grind

/-- In a truncated power recurrence, replacing t by s and rounding
the product down each cost at most ε per step. Here y is the previously
rounded power, x the exact power and z the next rounded power. -/
theorem power_step (t s x y z d ε : K) (ht : 0 ≤ t) (ht' : t ≤ 1)
    (hy : 0 ≤ y) (hy' : y ≤ 1) (hx : 0 ≤ x-y) (hx' : x-y ≤ d)
    (hs : 0 ≤ t-s) (hs' : t-s ≤ ε) (hz : 0 ≤ y*s-z) (hz' : y*s-z ≤ ε) :
    0 ≤ x*t-z ∧ x*t-z ≤ d+2*ε := by
  have h0 := OrderedRing.mul_nonneg hx ht
  have h1 := OrderedRing.mul_nonneg hy hs
  have h2 := OrderedRing.mul_le_mul_of_nonneg_left ht' hx
  have h3 := OrderedRing.mul_le_mul_of_nonneg_right hy' hs
  have eq : x*t-z = (x-y)*t + y*(t-s) + (y*s-z) := by grind
  rw [eq]
  grind

/-- Every q in the closed decimal bracket lies in the same visibility
cell. The factor 3 clears the denominator in t = 1 - 4q/3. -/
theorem grid_interval (q : K)
    (lo : 22139222157712458061741315580171 ≤ 10^32*q)
    (hi : 10^32*q ≤ 22139222157712458061741315580172) :
    3*774947198545 < 2^40*(3-4*q) ∧ 2^40*(3-4*q) < 3*774947198546 := by
  grind

/-- Product bound without a choice of sign for either factor. -/
theorem signed_product (r e f s : K) (hr : -e ≤ r) (hr' : r ≤ e)
    (hf : -s ≤ 2*f) (hf' : 2*f ≤ s) : 2*(r*f) ≤ e*s := by
  have h1 := OrderedRing.mul_nonneg (show 0 ≤ e-r by grind) (show 0 ≤ s+2*f by grind)
  have h2 := OrderedRing.mul_nonneg (show 0 ≤ e+r by grind) (show 0 ≤ s-2*f by grind)
  grind

/-- Twice Re(conj(x+iy) (r+it) (u+iv)), bounded using independent
real and imaginary entry errors. -/
theorem complex_entry (x y u v r t e f : K)
    (hr : -e ≤ r) (hr' : r ≤ e) (ht : -f ≤ t) (ht' : t ≤ f) :
    2*(r*(x*u + y*v) + t*(y*u - x*v)) ≤ (e+f)*((x^2+y^2)+(u^2+v^2)) := by
  let s := (x^2+y^2)+(u^2+v^2)
  have ha := OrderedRing.sq_nonneg (a := x+u)
  have hb := OrderedRing.sq_nonneg (a := y+v)
  have hc := OrderedRing.sq_nonneg (a := x-u)
  have hd := OrderedRing.sq_nonneg (a := y-v)
  have he := OrderedRing.sq_nonneg (a := y+u)
  have hf := OrderedRing.sq_nonneg (a := x-v)
  have hg := OrderedRing.sq_nonneg (a := y-u)
  have hh := OrderedRing.sq_nonneg (a := x+v)
  have h1 := signed_product r e (x*u+y*v) s hr hr' (by grind) (by grind)
  have h2 := signed_product t f (y*u-x*v) s ht ht' (by grind) (by grind)
  grind

variable {I : Type}

def total (indices : List I) (g : I → K) : K :=
  match indices with
  | [] => 0
  | i :: rest => g i + total rest g

def count (K : Type) [CommRing K] (indices : List I) : K :=
  total indices (fun _ => 1)

/-- Sum an entrywise estimate along one row. -/
theorem row_sum (indices : List I) (a e : K) (g f : I → K)
    (h : ∀ j, 2*g j ≤ e*(a+f j)) :
    2*total indices g ≤ e*(count K indices*a + total indices f) := by
  unfold count
  induction indices with
  | nil => simp only [total] <;> grind
  | cons j rest ih =>
    simp only [total]
    have hj := h j
    grind

/-- Sum over a rectangle, keeping both dimensions explicit. -/
theorem rectangle_sum (rows cols : List I) (e : K) (g : I → I → K) (f : I → K)
    (h : ∀ i j, 2*g i j ≤ e*(f i+f j)) :
    2*total rows (fun i => total cols (g i)) ≤
      e*(count K cols*total rows f + count K rows*total cols f) := by
  unfold count
  induction rows with
  | nil => simp only [total] <;> grind
  | cons i rest ih =>
    simp only [total]
    have hi := row_sum cols (f i) e (g i) f (h i)
    unfold count at hi
    grind

def normSq (x y : I → K) (i : I) := (x i)^2 + (y i)^2

def contribution (x y : I → K) (r t : I → I → K) (i j : I) :=
  r i j * (x i*x j + y i*y j) + t i j * (y i*x j - x i*y j)

def componentBounds (r t : I → I → K) (E : K) : Prop :=
  ∀ i j, ∃ e f : K, -e ≤ r i j ∧ r i j ≤ e ∧ -f ≤ t i j ∧ t i j ≤ f ∧ e+f ≤ E

/-- Component errors may vary between entries. A common bound E on
their sum yields a loss of at most n E times the squared norm.
The reverse inequality follows by replacing r and t with their negatives. -/
theorem perturbation (indices : List I) (x y : I → K) (r t : I → I → K) (E : K)
    (h : componentBounds r t E) :
    total indices (fun i => total indices (contribution x y r t i)) ≤
      count K indices * E * total indices (normSq x y) := by
  have hn (i : I) : 0 ≤ normSq x y i := by
    have := OrderedRing.sq_nonneg (a := x i)
    have := OrderedRing.sq_nonneg (a := y i)
    unfold normSq
    grind
  have hentry (i j : I) :
      2*contribution x y r t i j ≤ E*(normSq x y i + normSq x y j) := by
    obtain ⟨e, f, hr, hr', ht, ht', hsum⟩ := h i j
    have hp : 0 ≤ normSq x y i + normSq x y j := by
      have := hn i
      have := hn j
      grind
    calc
      _ ≤ (e+f)*(normSq x y i + normSq x y j) :=
        complex_entry (x i) (y i) (x j) (y j) (r i j) (t i j) e f hr hr' ht ht'
      _ ≤ _ := OrderedRing.mul_le_mul_of_nonneg_right hsum hp
  have := rectangle_sum indices indices E (contribution x y r t) (normSq x y) hentry
  grind

/-- Units of 2^(-64). A component error of 2^36 in each part, plus
a combined assembly error of 2^34, leaves a 2^(-18) lower bound after
a 2^(-17) shift. This statement takes the entry bounds as hypotheses. -/
theorem quadratic_margin (indices : List I) (x y : I → K) (r t : I → I → K)
    (hn : count K indices = 63) (h : componentBounds r t (2*2^36 + 2^34)) :
    2^46 * total indices (normSq x y) ≤
      2^47 * total indices (normSq x y) -
        total indices (fun i => total indices (contribution x y r t i)) := by
  have hp (is : List I) : 0 ≤ total is (normSq x y) := by
    induction is with
    | nil => simp only [total] <;> grind
    | cons i rest ih =>
      have := OrderedRing.sq_nonneg (a := x i)
      have := OrderedRing.sq_nonneg (a := y i)
      simp only [total]
      unfold normSq at *
      grind
  have hb := perturbation indices x y r t _ h
  rw [hn] at hb
  have := hp indices
  grind

end Ring

section Field
variable {K : Type} [Field K]

/-- Divide a three-term affine relation by the common scale z. -/
theorem normalize (u v w z x y t p : K) (hz : z ≠ 0)
    (hs : u*x + v*y + w*t = z*p) :
    (u/z)*x + (v/z)*y + (w/z)*t = p := by
  simp only [Field.div_eq_mul_inv]
  calc
    _ = z⁻¹ * (u*x + v*y + w*t) := by grind
    _ = p := by
      rw [hs, ← Semiring.mul_assoc, Field.inv_mul_cancel hz, Semiring.one_mul]

def arcX (a b : K) := (1-a*b) / (1+a*b)
def arcY (a b : K) := (a+b) / (1+a*b)

variable [LE K] [LT K] [LawfulOrderLT K] [IsLinearOrder K] [OrderedRing K]

/-- Conditional transfer from the cap inequality to every radial parameter.
No sign condition is imposed on the cross coefficient or on P'. -/
theorem pole_nonneg (R r P P' Q Q' G : K) (hR : 0 < R)
    (hr : 0 ≤ r) (hu : r ≤ R) (hP : 0 ≤ P) (hQ' : 0 ≤ Q')
    (h : ∀ c : K, 0 ≤ c → c ≤ 1 → 0 ≤ c^2 * (P + R^2 * P') + 4*c*R*G + Q) :
    0 ≤ P + r^2 * P' + 4*r*G + Q + r^2 * Q' := by
  let c := r / R
  have hc : c*R = r := Field.div_mul_cancel (Preorder.ne_of_gt hR)
  have hlo : 0 ≤ c := by
    apply (Field.IsOrdered.mul_le_mul_iff_of_pos_right hR).mp
    rw [hc, Semiring.zero_mul]
    exact hr
  have hhi : c ≤ 1 := by
    apply (Field.IsOrdered.mul_le_mul_iff_of_pos_right hR).mp
    rw [hc, Semiring.one_mul]
    exact hu
  have hsq : 0 ≤ 1 - c^2 := by
    have := OrderedRing.mul_le_mul_of_nonneg_left hhi hlo
    grind
  have hp := OrderedRing.mul_nonneg hsq hP
  have hq := OrderedRing.mul_nonneg (OrderedRing.sq_nonneg (a := r)) hQ'
  have hb := h c hlo hhi
  rw [pole_identity R r c P P' Q Q' G hc]
  grind

theorem arc_den {x y : K} (hx : 0 ≤ x) (hy : 0 ≤ y) : 0 < 1+x*y := by
  have := OrderedRing.mul_nonneg hx hy
  grind

/-- Nonnegative homogeneous weights give normalized coefficients.
Writing the third coefficient explicitly makes the two-point case
available by setting r = 0. -/
theorem projective_weights (a b c d e f s l m r scale : K)
    (h1 : 0 < 1+a*b) (h2 : 0 < 1+c*d) (h3 : 0 < 1+e*f) (hs : 0 < 1+s*s)
    (hl : 0 ≤ l) (hm : 0 ≤ m) (hr : 0 ≤ r) (ht : 0 < scale)
    (hw : l*(1+a*b) + m*(1+c*d) + r*(1+e*f) = scale*(1+s*s))
    (hxid : l*(1-a*b) + m*(1-c*d) + r*(1-e*f) = scale*(1-s*s))
    (hyid : l*(a+b) + m*(c+d) + r*(e+f) = scale*(s+s)) :
    let z := scale*(1+s*s)
    let u := l*(1+a*b)/z
    let v := m*(1+c*d)/z
    let w := r*(1+e*f)/z
    0 ≤ u ∧ 0 ≤ v ∧ 0 ≤ w ∧ u+v+w = 1 ∧
    u*arcX a b + v*arcX c d + w*arcX e f = arcX s s ∧
    u*arcY a b + v*arcY c d + w*arcY e f = arcY s s := by
  let z := scale*(1+s*s)
  have hz : 0 < z := OrderedRing.mul_pos ht hs
  have hn := Preorder.ne_of_gt hz
  have hdiv {n : K} (h : 0 ≤ n) : 0 ≤ n/z := by
    rw [Field.div_eq_mul_inv]
    exact OrderedRing.mul_nonneg h (Field.IsOrdered.inv_nonneg_iff.mpr (Preorder.le_of_lt hz))
  have hx {x y : K} (h : 0 < 1+x*y) : (1+x*y)*arcX x y = 1-x*y := by
    rw [CommSemiring.mul_comm]
    exact Field.div_mul_cancel (Preorder.ne_of_gt h)
  have hy {x y : K} (h : 0 < 1+x*y) : (1+x*y)*arcY x y = x+y := by
    rw [CommSemiring.mul_comm]
    exact Field.div_mul_cancel (Preorder.ne_of_gt h)
  refine ⟨hdiv (OrderedRing.mul_nonneg hl (Preorder.le_of_lt h1)),
          hdiv (OrderedRing.mul_nonneg hm (Preorder.le_of_lt h2)),
          hdiv (OrderedRing.mul_nonneg hr (Preorder.le_of_lt h3)), ?_, ?_, ?_⟩
  · simpa only [Semiring.mul_one] using
      normalize (l*(1+a*b)) (m*(1+c*d)) (r*(1+e*f)) z 1 1 1 1 hn
        (by simpa only [Semiring.mul_one] using hw)
  · apply normalize _ _ _ _ _ _ _ _ hn
    dsimp only [z]
    rw [Semiring.mul_assoc l, Semiring.mul_assoc m, Semiring.mul_assoc r,
        Semiring.mul_assoc scale, hx h1, hx h2, hx h3, hx hs]
    exact hxid
  · apply normalize _ _ _ _ _ _ _ _ hn
    dsimp only [z]
    rw [Semiring.mul_assoc l, Semiring.mul_assoc m, Semiring.mul_assoc r,
        Semiring.mul_assoc scale, hy h1, hy h2, hy h3, hy hs]
    exact hyid

/-- The normalized rational arc lies in the triangle of its endpoints
and the intersection of their tangents. The case a = b uses one vertex.
Only nonnegativity of the parameters is needed. -/
theorem arc_convex (a s b : K) (ha : 0 ≤ a) (hl : a ≤ s) (hr : s ≤ b) :
    ∃ u v w : K, 0 ≤ u ∧ 0 ≤ v ∧ 0 ≤ w ∧ u+v+w = 1 ∧
      u*arcX a a + v*arcX a b + w*arcX b b = arcX s s ∧
      u*arcY a a + v*arcY a b + w*arcY b b = arcY s s := by
  by_cases hab : a = b
  · have hs : s = a := by grind
    subst s
    exact ⟨1, 0, 0, by grind⟩
  have hs : 0 ≤ s := by grind
  have hb : 0 ≤ b := by grind
  have hba : 0 < b-a := by grind
  have hsquare : 0 < (b-a)^2 := by
    have := OrderedRing.mul_pos hba hba
    grind
  have hm : 0 ≤ 2*(b-s)*(s-a) :=
    OrderedRing.mul_nonneg (OrderedRing.mul_nonneg (by grind) (by grind)) (by grind)
  obtain ⟨hw, hx, hy⟩ := arc_coordinates a s b
  exact ⟨_, _, _, projective_weights a a a b b b s _ _ _ _
    (arc_den ha ha) (arc_den ha hb) (arc_den hb hb) (arc_den hs hs)
    OrderedRing.sq_nonneg hm OrderedRing.sq_nonneg hsquare hw hx hy⟩

/-- An interior mesh point is itself on the segment between the
two adjacent tangent intersections. No extra node is needed there. -/
theorem arc_knot (a b c : K) (ha : 0 ≤ a) (hl : a < b) (hr : b < c) :
    ∃ u v : K, 0 ≤ u ∧ 0 ≤ v ∧ u+v = 1 ∧
      u*arcX a b + v*arcX b c = arcX b b ∧
      u*arcY a b + v*arcY b c = arcY b b := by
  have hb : 0 ≤ b := by grind
  have hc : 0 ≤ c := by grind
  have h := projective_weights a b b c b b b (c-b) (b-a) 0 (c-a)
    (arc_den ha hb) (arc_den hb hc) (arc_den hb hb) (arc_den hb hb)
    (by grind) (by grind) (by grind) (by grind) (by grind) (by grind) (by grind)
  simp only [Semiring.zero_mul, Field.div_eq_mul_inv, Semiring.add_zero] at h
  exact ⟨_, _, h.1, h.2.1, h.2.2.2⟩

end Field

def qNum : Int := 22139222157712458061741315580171
def qDen : Int := 10^32
def grid : Int := 774947198545

/-- For q = n/10^32 this is floor(2^40 (1 - 4q/3)). -/
def gridIndex (n : Int) := (3*qDen - 4*n)*2^40 / (3*qDen)

theorem grid_endpoints : gridIndex qNum = grid ∧ gridIndex (qNum+1) = grid := by
  decide +kernel

/-- Multiply 2^(-17) - 63(2*2^36 / 2^64 + 2^(-30)) > 2^(-18) by 2^64. -/
theorem rounding_margin :
    (2:Int)^(64-17) - 63*(2*2^36 + 2^(64-30)) > 2^(64-18) := by
  decide +kernel

#print axioms pole_identity
#print axioms bloch_squares
#print axioms arc_coordinates
#print axioms chamber
#print axioms chamber_rays
#print axioms bisect
#print axioms power_step
#print axioms grid_interval
#print axioms signed_product
#print axioms complex_entry
#print axioms row_sum
#print axioms rectangle_sum
#print axioms perturbation
#print axioms quadratic_margin
#print axioms normalize
#print axioms pole_nonneg
#print axioms arc_den
#print axioms projective_weights
#print axioms arc_convex
#print axioms arc_knot
#print axioms grid_endpoints
#print axioms rounding_margin
end Depolarizing.Cover
