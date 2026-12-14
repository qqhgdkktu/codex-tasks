import formal.Septuple

namespace General
open Septuple
set_option maxHeartbeats 6000000

def sample : List Rat :=
  [79744/3335, -3335/79744, 4532352/44778125,
   719565/901784, 2173875/831082, 245754057/11562880]

def roots : List (List Rat) :=
  [[0, 5317/2875, 38855/8671, 5317/667, 3272/145],
   [15542/15575, 409/416, 9407/9968, 26585/79744],
   [7771/7475, 80573/71645, 138242/77875],
   [60941/34684, 51125/12064], [2174653/289072], []]

theorem sample_valid : sample.length = 6 ∧ Tuple sample ∧
    1 + (79744/3335:Rat)*(-3335/79744) = 0 := by
  refine ⟨rfl, ⟨?_, ?_, certificate_sound (rows := roots) ?_⟩, ?_⟩ <;> decide +kernel

/-- An exact criterion for the two individual square conditions.
The product alone can be square with neither factor a square. -/
theorem split_pair (a x y : Rat) (ha : a ≠ 0) (hne : x ≠ y) :
    Edge a x ∧ Edge a y ↔
    ∃ w v : Rat, w^2 = 1 + a*(x+y) + a^2*(x*y) ∧
      v^2 = 2+a*(x+y)+2*w ∧ v ≠ 0 := by
  constructor
  · rintro ⟨⟨r, hr⟩, ⟨s, hs⟩⟩
    by_cases h : r+s = 0
    · have hxy : a*(x-y)=0 := by grind
      rcases Rat.mul_eq_zero.mp hxy with e | e <;> grind
    · exact ⟨r*s, r+s, by grind, by grind, h⟩
  · rintro ⟨w,v,hw,hv,h0⟩
    let d := a*(x-y)/v
    have hd : d*v = a*(x-y) := by
      exact Rat.div_mul_cancel h0
    have hp : (d^2-(2 + a*(x+y) - 2*w))*v^2 = 0 := by
      rw [show (d^2-(2 + a*(x+y) - 2*w))*v^2 =
        (d*v)^2 - (2+a*(x+y)-2*w)*v^2 by grind only, hd, hv]
      rw [show (a*(x-y))^2 - (2+a*(x+y)-2*w)*(2+a*(x+y)+2*w) =
        4*(w^2-(1+a*(x+y)+a^2*(x*y))) by grind only, hw]
      grind only
    have hh : d^2 = 2+a*(x+y)-2*w := by
      rcases Rat.mul_eq_zero.mp hp with e | e
      · grind
      · have : v*v = 0 := by grind
        rcases Rat.mul_eq_zero.mp this with f | f <;> contradiction
    refine ⟨⟨(v+d)/2, ?_⟩, ⟨(v-d)/2, ?_⟩⟩
    · rw [show ((v+d)/2)^2 = (v^2+2*(d*v)+d^2)/4 by grind only, hd, hh, hv]
      grind only
    · rw [show ((v-d)/2)^2 = (v^2-2*(d*v)+d^2)/4 by grind only, hd, hh, hv]
      grind only

theorem centre_factorization (t s p u q : Rat) :
    (t^2-s*t+p)*(1+u*t+q*t^2) - (t^2-u*t+q)*(1+s*t+p*t^2)
      = (1+t^2)*((q-p)*(t^2-1)+((1+p)*u-(1+q)*s)*t) := by
  grind

/-- The transformation is taken on its ordinary affine chart. -/
theorem polar_identity (b x y : Rat) :
    b^2*((1+b*x)*(1+b*y)+(b-x)*(b-y)) =
      b^2*(1+b^2)*(1+x*y) := by grind


/-- Remove a nonzero square multiplier, preserving an explicit witness. -/
theorem remove_square (u v z : Rat) (h : u ≠ 0) (e : u^2 * z = v^2) :
    ∃ r : Rat, z = r^2 := by
  let r := v/u
  have hr : r*u = v := Rat.div_mul_cancel h
  have h0 : ((z-r^2)*u)*u = 0 := by
    rw [show ((z-r^2)*u)*u = u^2*z - (r*u)^2 by grind only, hr, e]
    grind only
  have h1 := (Rat.mul_eq_zero.mp h0).resolve_right h
  have h2 := (Rat.mul_eq_zero.mp h1).resolve_right h
  exact ⟨r, by grind⟩

/-- Transport a root to the companion m of t. -/
theorem companion_edge (b c x y t m : Rat)
    (ht : (1+c*t)*m = b-t) (hxy : (1+b*x)*y = c-x)
    (hc : 1+c*t ≠ 0) (cx : Edge c t) (hx : Edge x b) (hy : Edge y t) :
    Edge x m := by
  obtain ⟨u,hu⟩ := cx
  obtain ⟨v,hv⟩ := hx
  obtain ⟨w,hw⟩ := hy
  have hn : u ≠ 0 := by grind
  have hh : (1+c*t)*(1+x*m)=(1+x*b)*(1+y*t) := by grind
  apply remove_square u (v*w) _ hn
  rw [← hu, hh, hv, hw]
  grind only

/-- The mutually compatible pair is obtained without the edge b,t. -/
theorem companion_mutual (a q b c t m : Rat)
    (hap : a*q = -1) (hs : a+q=b+c)
    (ht : (1+c*t)*m = b-t) (hc : 1+c*t ≠ 0)
    (ct : Edge c t) (at' : Edge a t) (qt : Edge q t) :
    Edge t m := by
  obtain ⟨u,hu⟩ := ct
  obtain ⟨v,hv⟩ := at'
  obtain ⟨w,hw⟩ := qt
  have hn : u ≠ 0 := by grind
  have hh : (1+c*t)*(1+t*m)=(1+a*t)*(1+q*t) := by grind
  apply remove_square u (v*w) _ hn
  rw [← hu, hh, hv, hw]
  grind only

theorem companion_constants :
    let a : Rat := 79744/3335
    let q : Rat := -3335/79744
    let d : Rat := 4532352/44778125
    let e : Rat := 719565/901784
    let c : Rat := 2173875/831082
    let b : Rat := 245754057/11562880
    a*q = -1 ∧ a+q=b+c ∧ (1+b*a)*q=c-a ∧ (1+b*q)*a=c-q ∧
    (1+b*d)*e=c-d ∧ (1+b*e)*d=c-e ∧ (1+b*c)*0=c-c := by
  decide +kernel

#check @remove_square
#check @companion_edge
#check @companion_mutual
#check @companion_constants
#print axioms remove_square
#print axioms companion_edge
#print axioms companion_mutual
#print axioms companion_constants


#check @sample_valid
#check @split_pair
#check @centre_factorization
#check @polar_identity
#print axioms sample_valid
#print axioms split_pair
#print axioms centre_factorization
#print axioms polar_identity
end General
