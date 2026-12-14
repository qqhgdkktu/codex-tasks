import Std

/- Mikita Aharodni, 14 December 2026.
   The rational identities used in the two reductions.
   Rank bounds and point counts are outside this file. -/
namespace Affine
set_option maxHeartbeats 1500000

def Edge (a b : Rat) : Prop := ∃ r : Rat, 1+a*b=r^2
def Law (T : Rat → Prop) (a b : Rat) : Prop :=
  ∀ t, T t → ∃ r : Rat, a+b*t=r^2
def Hit (T : Rat → Prop) (c d x : Rat) : Prop :=
  ∀ t, T t → Edge x (c+d*t)

theorem toLaw (T : Rat → Prop) (c d x : Rat) (h : Hit T c d x) :
    Law T (1+x*c) (x*d) := by
  intro t ht
  obtain ⟨r, hr⟩ := h t ht
  exact ⟨r, by grind only⟩

theorem affineExclusion (T : Rat → Prop)
    (none : ∀ a b, b ≠ 0 → ¬ Law T a b) (c d x : Rat) (hd : d ≠ 0)
    (h : Hit T c d x) : x = 0 := by
  apply Classical.byContradiction
  intro hx
  have hn : x*d ≠ 0 := by
    intro e
    exact hx ((Rat.mul_eq_zero.mp e).resolve_right hd)
  exact none _ _ hn (toLaw T c d x h)

theorem twoLaws (T : Rat → Prop) (c d x y : Rat)
    (hd : d ≠ 0) (hx : x ≠ 0) (hy : y ≠ 0) (hne : x ≠ y)
    (h : Hit T c d x) (g : Hit T c d y) :
    ∃ a b e f : Rat, b ≠ 0 ∧ f ≠ 0 ∧ a*f-e*b ≠ 0 ∧ Law T a b ∧ Law T e f := by
  refine ⟨1+x*c, x*d, 1+y*c, y*d, ?_, ?_, ?_, toLaw T c d x h, toLaw T c d y g⟩
  · intro eq
    exact hx ((Rat.mul_eq_zero.mp eq).resolve_right hd)
  · intro eq
    exact hy ((Rat.mul_eq_zero.mp eq).resolve_right hd)
  · intro eq
    have e : (y-x)*d=0 := by grind only
    have h0 := (Rat.mul_eq_zero.mp e).resolve_right hd
    exact hne (by grind)

theorem scaledEdge (i j d u : Rat) (h : u*d=1)
    (he : Edge (d*i) (d*j)) : ∃ v : Rat, u^2+i*j=v^2 := by
  obtain ⟨r, e⟩ := he
  refine ⟨u*r, ?_⟩
  rw [show (u*r)^2=u^2*r^2 by grind only, ← e,
      show u^2*(1+d*i*(d*j))=u^2+(u*d)^2*(i*j) by grind only, h]
  grind only

theorem cubic (i j k l d : Rat) (hd : d ≠ 0)
    (h : Edge (d*i) (d*j)) (g : Edge (d*k) (d*l)) :
    ∃ X Y u v w : Rat, X ≠ 0 ∧ X=u^2 ∧ X+i*j=v^2 ∧ X+k*l=w^2 ∧
      Y^2=X*(X+i*j)*(X+k*l) := by
  let u := (1:Rat)/d
  have hu : u*d=1 := Rat.div_mul_cancel hd
  obtain ⟨v,hv⟩ := scaledEdge i j d u hu h
  obtain ⟨w,hw⟩ := scaledEdge k l d u hu g
  refine ⟨u^2,u*v*w,u,v,w,?_,rfl,hv,hw,?_⟩
  · intro e
    have h1 : (u*d)^2=0 := by rw [show (u*d)^2=u^2*d^2 by grind only,e]; grind only
    rw [hu] at h1
    grind
  · rw [hv,hw]
    grind only

-- If X-r, X-s, X-t are the three squares, this line meets the cubic
-- at X and has double contact at X+uv+uw+vw. This is purely polynomial.
theorem tangent (z X u v w : Rat) :
    (z-X+u^2)*(z-X+v^2)*(z-X+w^2) - ((u+v+w)*(z-X)-u*v*w)^2 =
       (z-X)*(z-X-(u*v+u*w+v*w))^2 := by
  grind only

-- Put a=1+u, b=1+v, c=1+w. The numerator of x(2P)-1 is F.
def F (a b c : Rat) : Rat := (a*b+b*c+c*a)^2-4*a*b*c*(a+b+c)

theorem orderThree (a b c : Rat) :
    F a b c = (a*b+a*c-b*c)^2-4*a^2*b*c := by
  unfold F
  grind only

theorem orderFour (a b c : Rat) :
    F a b c + 4*a*b*c*a = (a*b+a*c-b*c)^2 := by
  unfold F
  grind only

theorem factorThree (u v w : Rat) :
    F (u^2) (v^2) (w^2) =
      (u*v+u*w-v*w)*(u*v+u*w+v*w)*(u*v-u*w-v*w)*(u*v-u*w+v*w) := by
  unfold F
  grind only

#print axioms orderThree
#print axioms orderFour
#print axioms factorThree
#print axioms toLaw
#print axioms affineExclusion
#print axioms twoLaws
#print axioms scaledEdge
#print axioms cubic
#print axioms tangent
end Affine
