import Std

/- Mikita Aharodni, 13 December 2026.
   The rational transfers and the finite calculation in the 37-adic disk.
   The rank certificates, formal group and height arguments are separate. -/
namespace Seventh
set_option maxHeartbeats 6000000
set_option maxRecDepth 10000

theorem transfer (a x D z t u : Rat)
    (hx : x = D*z^2) (hz : z*t=1) (hu : 1+a*x=u^2) :
    t^2+a*D=(t*u)^2 := by
  calc
    t^2+a*D = t^2+a*D*(z*t)^2 := by rw [hz]; grind only
    _ = t^2*(1+a*x) := by rw [hx]; grind only
    _ = (t*u)^2 := by rw [hu]; grind only

theorem twist (a b c x D z t u v w : Rat)
    (hx : x = D*z^2) (hz : z*t=1)
    (ha : 1+a*x=u^2) (hb : 1+b*x=v^2) (hc : 1+c*x=w^2) :
    (t^2+a*D)*(t^2+b*D)*(t^2+c*D)=((t*u)*(t*v)*(t*w))^2 := by
  rw [transfer _ _ _ _ _ _ hx hz ha,transfer _ _ _ _ _ _ hx hz hb,
      transfer _ _ _ _ _ _ hx hz hc]
  grind only

theorem denominator (m d u : Int) (h : u^2=9*d*(9*d+5*m)) :
    (18*d+5*m-2*u)*(18*d+5*m+2*u)=25*m^2 := by
  grind

theorem integralModel (x : Rat) :
    (1485*x+2673)*(1485*x-972)*(1485*x-1100) =
    53460^2*(1-55*x/36)*(1-27*x/20)*(1+5*x/9) := by
  grind only

theorem linearNorm (A B f C D p : Int) :
    (A+p*C)^2 - f*(B+p*D)^2 =
    (A^2-f*B^2) + 2*p*(A*C-f*B*D) + p^2*(C^2-f*D^2) := by
  grind only

-- Low-degree coefficient first. Multiplication is ordinary convolution.
def plus : List Nat → List Nat → List Nat
  | [], ys => ys
  | xs, [] => xs
  | x::xs, y::ys => (x+y)::plus xs ys

def times : List Nat → List Nat → List Nat
  | [], _ => []
  | x::xs, ys => plus (ys.map fun y => x*y) (0::times xs ys)

def modList (xs : List Nat) (m : Nat) := xs.map fun x => x%m
def F : List Nat := [1,515,1361,1024,513,1060]
def A : List Nat := [36,20,31,34,36,1,16,25,8,3,20,8,21,31,30,7,12,21,23,14,4,20,31,28,23,9,10]
def B : List Nat := [1,0,25,1,0,3,34,18,9,2,22,2,17,33,1,11,30,11,17,5,2,1,5,27]
def N : List Nat := [1295,925,1221,185,407,444,888,1221,555,925,370,1221,962,407,74,962,925,333,888,999,555,1295,222,1258,1332,222,407,962,296,407,777,925,592,777,407,777,1036,740,148,481,1110,592,407,777,703,925,518,481,740,111,222,925,100]
def G : List Nat := [1,20,12,7,7,9,27,19,12,28,10,11,34,29,2,8,16,9,26,23,7,2,33,17,1,30,20,30,9,2,5,26,36,17,8,18,0,1,3,31,9,8,11,7,7,32,20,26,3,35,10]

theorem quintic : modList ([1020,906,389,144,794].foldl
    (fun f a => times f [1,a]) [1]) 1369 = F := by decide +kernel

theorem norm : modList (times A A) 1369 =
    modList (plus N (times F (times B B))) 1369 := by decide +kernel

theorem monomial : modList N 37 = List.replicate 52 0 ++ [26] := by decide +kernel

theorem inverse : modList ((times F (times G G)).take 51) 37 =
    1 :: List.replicate 50 0 := by decide +kernel

theorem obstruction : ((N.take 51).zipWith (fun a b => (a/37)*b)
    G.reverse).sum % 37 = 11 := by decide +kernel

theorem transverse : (26*36 : Nat) % 37 = 11 ∧ (36:Nat)%37 ≠ 0 := by decide +kernel
end Seventh
#check Seventh.transfer
#print axioms Seventh.transfer
#check Seventh.twist
#print axioms Seventh.twist
#check Seventh.denominator
#print axioms Seventh.denominator
#check Seventh.integralModel
#print axioms Seventh.integralModel
#check Seventh.linearNorm
#print axioms Seventh.linearNorm
#check Seventh.quintic
#print axioms Seventh.quintic
#check Seventh.norm
#print axioms Seventh.norm
#check Seventh.monomial
#print axioms Seventh.monomial
#check Seventh.inverse
#print axioms Seventh.inverse
#check Seventh.obstruction
#print axioms Seventh.obstruction
#check Seventh.transverse
#print axioms Seventh.transverse
