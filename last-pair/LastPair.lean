import Std

/- Mikita Aharodni, 13 December 2026.
   The regular-fifth implication over all of ℚ, including a zero square.
   No Mathlib, PaperLib, external theorems or nonstandard axioms. -/
namespace LastPair
set_option maxHeartbeats 4500000

def Edge (a b : Rat) : Prop := ∃ t : Rat, 1+a*b=t^2
def R (a b c d e : Rat) : Rat :=
  (a+b+c+d+e-a*b*c*d*e)^2 -
    4*(1+a*b+a*c+a*d+a*e+b*c+b*d+b*e+c*d+c*e+d*e+
       a*b*c*d+a*b*c*e+a*b*d*e+a*c*d*e+b*c*d*e)

theorem triangle (a b c d e : Rat) :
    (b+c+d+2*b*c*d-a-e+a*b*c*d*e)^2 -
      4*(1+b*c)*(1+b*d)*(1+c*d)*(1+a*e) = R a b c d e := by
  unfold R
  grind only

theorem star (a b c d e : Rat) :
    (2+a*(b+c+d+e-a-a*b*c*d*e))^2 -
      4*(1+a*b)*(1+a*c)*(1+a*d)*(1+a*e) = a^2 * R a b c d e := by
  unfold R
  grind only

theorem sq_nonneg (u : Rat) : 0 ≤ u^2 := by
  by_cases h : 0 ≤ u
  · rw [show u^2 = u*u by grind only]
    exact Rat.mul_nonneg h h
  · have hn : 0 ≤ -u := by grind
    rw [show u^2 = (-u)*(-u) by grind only]
    exact Rat.mul_nonneg hn hn

theorem share (a b c : Rat) (h : 1+a*b = 0) (k : 1+a*c = 0) : b=c := by
  have h0 : a*(b-c)=0 := by grind
  have ha : a ≠ 0 := by intro f; subst a; grind
  have := (Rat.mul_eq_zero.mp h0).resolve_left ha
  grind

theorem disjoint (a b c d : Rat) (ac : Edge a c) (ad : Edge a d)
    (bc : Edge b c) (bd : Edge b d) (hac : a ≠ c) (had : a ≠ d)
    (hab : 1+a*b=0) (hcd : 1+c*d=0) : False := by
  obtain ⟨r, hr⟩ := ac
  obtain ⟨s, hs⟩ := ad
  obtain ⟨u, hu⟩ := bc
  obtain ⟨v, hv⟩ := bd
  have h : (r*s)^2 + (a*u*v)^2=0 := by
    rw [show (r*s)^2+(a*u*v)^2 = r^2*s^2+a^2*u^2*v^2 by grind only,
      ← hr, ← hs, ← hu, ← hv]
    rw [show (1+a*c)*(1+a*d)+a^2*(1+b*c)*(1+b*d) =
         (1+a*b)*(a*(c+d)+(a*b-1)*c*d)+(1+a^2)*(1+c*d) by grind only,
        hab,hcd]
    grind only
  have h1 := sq_nonneg (r*s)
  have h2 := sq_nonneg (a*u*v)
  have hz : (1+a*c)*(1+a*d)=0 := by
    rw [hr,hs,show r^2*s^2=(r*s)^2 by grind only]
    grind
  rcases Rat.mul_eq_zero.mp hz with h0 | h0
  · exact had (share c a d (by grind) hcd)
  · exact hac (share d a c (by grind) (by grind))

theorem cancel_sq (u v z : Rat) (hu : u ≠ 0) (e : u^2 * z = v^2) :
    ∃ r : Rat, z = r^2 := by
  let r := v/u
  have hr : r*u = v := Rat.div_mul_cancel hu
  have h0 : ((z-r^2)*u)*u = 0 := by
    rw [show ((z-r^2)*u)*u = u^2*z - (r*u)^2 by grind only, hr, e]
    grind only
  have h1 := (Rat.mul_eq_zero.mp h0).resolve_right hu
  have h2 := (Rat.mul_eq_zero.mp h1).resolve_right hu
  exact ⟨r, by grind⟩

theorem divide_three (x y z f t : Rat) (hx : ∃ r : Rat, x=r^2)
    (hy : ∃ r : Rat, y=r^2) (hz : ∃ r : Rat, z=r^2)
    (hn : x*y*z ≠ 0) (h : t^2-4*x*y*z*f=0) : ∃ s : Rat, f=s^2 := by
  obtain ⟨r, rfl⟩ := hx
  obtain ⟨s, rfl⟩ := hy
  obtain ⟨u, rfl⟩ := hz
  have hk : (2*r*s*u)^2 = 4*(r^2*s^2*u^2) := by grind only
  have hh : 2*r*s*u ≠ 0 := by
    intro he
    rw [he] at hk
    grind
  exact cancel_sq (2*r*s*u) t f hh (by grind)

theorem flip {a b : Rat} (h : Edge a b) : Edge b a := by
  unfold Edge at *
  rw [show b*a=a*b by grind only]
  exact h

theorem main_edge (a b c d e : Rat)
    (hab : a ≠ b) (hac : a ≠ c) (had : a ≠ d)
    (ab : Edge a b) (ac : Edge a c) (ad : Edge a d)
    (bc : Edge b c) (bd : Edge b d) (cd : Edge c d)
    (h : R a b c d e = 0) : Edge a e := by
  by_cases hn : (1+b*c)*(1+b*d)*(1+c*d) ≠ 0
  · exact divide_three _ _ _ _ _ bc bd cd hn ((triangle a b c d e).trans h)
  have hs : (1+a*b)*(1+a*c)*(1+a*d) ≠ 0 := by
    intro hi
    have ht := Classical.byContradiction (p := (1+b*c)*(1+b*d)*(1+c*d)=0) hn
    simp only [Rat.mul_eq_zero] at hi ht
    rcases hi with (h1|h1)|h1 <;> rcases ht with (h2|h2)|h2
    · exact hac (share b a c (by grind) h2)
    · exact had (share b a d (by grind) h2)
    · exact disjoint a b c d ac ad bc bd hac had h1 h2
    · exact hab (share c a b (by grind) (by grind))
    · exact disjoint a c b d ab ad (flip bc) cd hab had h1 h2
    · exact had (share c a d (by grind) h2)
    · exact disjoint a d b c ab ac (flip bd) (flip cd) hab hac h1 h2
    · exact hab (share d a b (by grind) (by grind))
    · exact hac (share d a c (by grind) (by grind))
  apply divide_three _ _ _ _ _ ab ac ad hs
  rw [star,h]
  grind only

theorem all_four (a b c d e : Rat)
    (hab : a ≠ b) (hac : a ≠ c) (had : a ≠ d)
    (hbc : b ≠ c) (hbd : b ≠ d) (hcd : c ≠ d)
    (ab : Edge a b) (ac : Edge a c) (ad : Edge a d)
    (bc : Edge b c) (bd : Edge b d) (cd : Edge c d)
    (h : R a b c d e = 0) : Edge a e ∧ Edge b e ∧ Edge c e ∧ Edge d e := by
  refine ⟨main_edge a b c d e hab hac had ab ac ad bc bd cd h,
    main_edge b a c d e (Ne.symm hab) hbc hbd (flip ab) bc bd ac ad cd ?_,
    main_edge c a b d e (Ne.symm hac) (Ne.symm hbc) hcd (flip ac) (flip bc) cd ab ad bd ?_,
    main_edge d a b c e (Ne.symm had) (Ne.symm hbd) (Ne.symm hcd) (flip ad)
      (flip bd) (flip cd) ab ac bc ?_⟩ <;> unfold R at * <;> grind

/-- If the last square fails then this regular-quintuple equation cannot hold,
even if one of the known squares is zero. -/
theorem failed_pair (a b c d e : Rat)
    (hab : a ≠ b) (hac : a ≠ c) (had : a ≠ d)
    (ab : Edge a b) (ac : Edge a c) (ad : Edge a d)
    (bc : Edge b c) (bd : Edge b d) (cd : Edge c d)
    (bad : ¬ Edge a e) : R a b c d e ≠ 0 :=
  fun h => bad (main_edge a b c d e hab hac had ab ac ad bc bd cd h)

/-- A quartet on the pole of the rational formula, with a genuine finite fifth. -/
theorem product_one_example :
    let a : Rat := 33/280
    let b : Rat := 77/270
    let c : Rat := 384/385
    let d : Rat := 2625/88
    let e : Rat := 179282364800/39748864347
    a*b*c*d=1 ∧ R a b c d e=0 ∧ e≠0 ∧ a<b ∧ b<c ∧ c<e ∧ e<d ∧
    Edge a b ∧ Edge a c ∧ Edge a d ∧ Edge b c ∧ Edge b d ∧ Edge c d ∧
    Edge a e ∧ Edge b e ∧ Edge c e ∧ Edge d e := by
  refine ⟨?_,?_,?_,?_,?_,?_,?_,⟨61/60,?_⟩,⟨37/35,?_⟩,⟨17/8,?_⟩,
    ⟨17/15,?_⟩,⟨37/12,?_⟩,⟨61/11,?_⟩,⟨142453/115107,?_⟩,
    ⟨1566427/1035963,?_⟩,⟨269917/115107,?_⟩,⟨1340107/115107,?_⟩⟩ <;> decide +kernel

/-- A mixed-sign quartet. The zero square lies in the opposite triangle for b. -/
theorem zero_example :
    let a : Rat := 3/80
    let b : Rat := -132/125
    let c : Rat := -155/48
    let d : Rat := -80/3
    let e : Rat := -76/15
    1+a*d=0 ∧ R a b c d e=0 ∧ d<e ∧ e<c ∧ c<b ∧ b<0 ∧ 0<a ∧
    Edge a b ∧ Edge a c ∧ Edge a d ∧ Edge b c ∧ Edge b d ∧ Edge c d ∧
    Edge a e ∧ Edge b e ∧ Edge c e ∧ Edge d e := by
  refine ⟨?_,?_,?_,?_,?_,?_,?_,⟨49/50,?_⟩,⟨15/16,?_⟩,⟨0,?_⟩,
    ⟨21/10,?_⟩,⟨27/5,?_⟩,⟨28/3,?_⟩,⟨9/10,?_⟩,
    ⟨63/25,?_⟩,⟨25/6,?_⟩,⟨35/3,?_⟩⟩ <;> decide +kernel

end LastPair
#check LastPair.triangle
#print axioms LastPair.triangle
#check LastPair.star
#print axioms LastPair.star
#check LastPair.sq_nonneg
#print axioms LastPair.sq_nonneg
#check LastPair.share
#print axioms LastPair.share
#check LastPair.disjoint
#print axioms LastPair.disjoint
#check LastPair.cancel_sq
#print axioms LastPair.cancel_sq
#check LastPair.divide_three
#print axioms LastPair.divide_three
#check LastPair.flip
#print axioms LastPair.flip
#check LastPair.main_edge
#print axioms LastPair.main_edge
#check LastPair.all_four
#print axioms LastPair.all_four
#check LastPair.failed_pair
#print axioms LastPair.failed_pair
#check LastPair.product_one_example
#print axioms LastPair.product_one_example
#check LastPair.zero_example
#print axioms LastPair.zero_example
