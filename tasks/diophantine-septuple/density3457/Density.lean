import Std

/- Mikita Aharodni, 15 December 2026.
   Selected polynomial identities over Rat and a finite sign test.
   No elliptic group or density theorem is assumed or formalized. -/
namespace Density

def num (x : Rat) := x*(x+1056)*(4*x-3861)
def den (x : Rat) := (x-1296)^2

theorem translate1 (x : Rat) :
    num x + 3993*den x = 4*(x+2673)*(x-792)^2 := by
  unfold num den
  grind only

theorem translate2 (x : Rat) :
    num x - 507*den x = 4*(x-972)*(x+468)^2 := by
  unfold num den
  grind only

theorem translate3 (x : Rat) :
    num x - 33275*den x = 4*(x-1100)*(x-3564)^2 := by
  unfold num den
  grind only

theorem conic (t c : Rat) :
    (t^2-c)^2 - (t^2-c+2*(c-t))^2 = 4*t*(t-1)*(t-c) := by
  grind only

theorem quarticNorm (z : Rat) :
    (z^2-550*z-30700)^2 - 22*(40*z+4000)^2 =
    (z^2+24300)^2 - 1100*z*(z-243)*(z+100) := by
  grind only

theorem normDescent (x y s : Rat) (h : x^2-22*y^2=s^2) :
    (x+s)^2+22*y^2 = 2*(x+s)*x ∧ 2*(x+s)*y = 2*x*y+2*s*y := by
  constructor <;> grind only

def candidates : List Int :=
  [-1,2,3,5,7,11].foldl (fun w z => w ++ w.map (fun x => x*z)) [1]

def passes (x : Int) (p : Nat) : Bool :=
  x ^ (p/2) % (p:Int) == 1

theorem signKernel :
    candidates.filter (fun x => [13,29,59,61,79].all (passes x)) = [1,22] := by
  decide +kernel

#print axioms translate1
#print axioms translate2
#print axioms translate3
#print axioms conic
#print axioms quarticNorm
#print axioms normDescent
#print axioms signKernel

end Density
