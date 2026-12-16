import Std
/- Mikita Aharodni, 15 December 2026.
   A parity relation for all finite products of the allowed generators.
   The integer inputs from valuations in E_38 are checked separately. -/

namespace Tower3457

structure Observation where
  norm : Int
  faceA : Int
  faceB : Int

def Observation.valid (x : Observation) : Prop :=
  (x.norm - x.faceA - x.faceB) % 2 = 0

/-- A mask for a conjugate of one certified lift, or a factor with even
    norm and face sums. The three fields record parities at 223,409,487. -/
def Allowed (x : Observation) : Prop :=
    (x.norm % 2 = 0 ∧ x.faceA % 2 = 0 ∧ x.faceB % 2 = 0) ∨
    (x.norm % 2 = 1 ∧ x.faceA % 2 = 1 ∧ x.faceB % 2 = 0) ∨
    (x.norm % 2 = 1 ∧ x.faceA % 2 = 0 ∧ x.faceB % 2 = 1)

inductive Generated : Observation → Prop
  | generator (x : Observation) : Allowed x → Generated x
  | product (x y : Observation) : Generated x → Generated y →
      Generated ⟨x.norm+y.norm, x.faceA+y.faceA, x.faceB+y.faceB⟩
  | inverse (x : Observation) : Generated x →
      Generated ⟨-x.norm, -x.faceA, -x.faceB⟩

theorem faceFormula (x : Observation) (hx : Generated x) : x.valid := by
  induction hx with
  | generator y hy =>
    unfold Observation.valid
    unfold Allowed at hy
    omega
  | product y z _ _ iy iz =>
    unfold Observation.valid at *
    dsimp
    omega
  | inverse y _ iy =>
    unfold Observation.valid at *
    dsimp
    omega

theorem threePrimesObstruction (x : Observation) (hx : Generated x)
    (other : Int) (even : other % 2 = 0)
    (target : (x.norm+other) % 2 = 1) :
    x.faceA % 2 = 1 ∨ x.faceB % 2 = 1 := by
  have g := faceFormula x hx
  unfold Observation.valid at g
  omega

#print axioms faceFormula
#print axioms threePrimesObstruction
#check @threePrimesObstruction
end Tower3457
