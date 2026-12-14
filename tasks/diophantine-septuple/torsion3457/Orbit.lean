import Std

/- Mikita Aharodni, 14 December 2026.
   The finite calculation and algebra only. The identification of the
   group, local reduction and height theory are in the written argument. -/
namespace Orbit3457
set_option maxHeartbeats 8000000
set_option maxRecDepth 8192

def F (a b c : Rat) : Rat := (a*b+a*c+b*c)^2-4*a*b*c*(a+b+c)

theorem markedTwist (a b c : Rat) :
    let d := a*b*c
    (d^2)^2 = (d*a)*(d*b)*(d*c) := by
  dsimp
  grind only

theorem doubledFactor (a b c : Rat) :
    F a b c + 4*(a*b*c)*a = (a*b+a*c-b*c)^2 := by
  unfold F
  grind only

theorem order3Factors (u v w : Rat) :
    F (u^2) (v^2) (w^2) =
    (u*v+u*w+v*w)*(u*v+u*w-v*w)*(u*v-u*w+v*w)*(u*v-u*w-v*w) := by
  unfold F
  grind only

theorem tangentAtP (X Y : Rat)
    (h : Y^2=X^3+601*X^2-4469256*X+2857971600) :
    (Y-53460)^2-(601+X)*X^2 = -4469256*X+5715943200-106920*Y := by
  grind only

theorem sizeProduct (d N U : Int) (h : U^2=9*d*(9*d+5*N)) :
    (18*d+5*N-2*U)*(18*d+5*N+2*U)=25*N^2 := by
  grind only

abbrev Pt := Option (Nat × Nat)
def P (p : Nat) : Pt := some (0, 53460 % p)
def S (p : Nat) : Pt := some (1296 % p, 15876 % p)

def add (p : Nat) (u v : Pt) : Pt :=
  match u, v with
  | none, t => t
  | t, none => t
  | some (x,y), some (z,w) =>
    if x == z && (y+w)%p == 0 then none
    else
      let n := if x == z then (3*x*x+1202*x+p-4469256%p)%p else (y+p-w)%p
      let d := if x == z then (2*y)%p else (x+p-z)%p
      let m := (n*(d^(p-2)%p))%p
      let a := (m*m+3*p-601%p-x-z)%p
      some (a,(m*(x+p-a)+p-y)%p)

def times (p : Nat) (t : Pt) : Nat → Pt
  | 0 => none
  | n+1 => add p (times p t n) t

def compatible (p : Nat) (u v : Pt) : Bool :=
  let f := match u,v with
    | none, none => 1
    | some (x,_), none | none, some (x,_) => x
    | some (x,_), some (z,_) => 1485^2+x*z
  ((f%p)^((p-1)/2))%p != p-1

def tests : List (Nat × Nat) :=
  [(13,6),(17,4),(19,12),(23,12),(73,12),(103,4),(199,3),(211,12),(337,6)]

def baseOK (p r : Nat) : Bool :=
  (12%r == 0) && (times p (P p) r == none) && (times p (S p) 3 == none)

def orbit (p m j : Nat) : Pt := add p (times p (P p) m) (times p (S p) j)
def passes (m j k : Nat) : Bool :=
  tests.all fun (p,_) => compatible p (orbit p m j) (orbit p 5 k)
def seedRow (m : Nat) : List (Nat × Nat × List Nat) :=
  [0,1,2].filterMap fun j =>
    let ks := [0,1,2].filter (passes m j)
    if ks.isEmpty then none else some (m,j,ks)

theorem periods : (tests.all fun (p,r) => baseOK p r) = true := by decide +kernel

theorem oddResidues :
    ([1,3,5,7,9,11].flatMap seedRow) =
      [(1,0,[0,1,2]), (5,0,[1,2]), (5,1,[0,2]), (5,2,[0,1]),
       (7,0,[1,2]), (7,1,[0,1]), (7,2,[0,2]), (11,0,[0,1,2])] := by
  decide +kernel

#print axioms markedTwist
#print axioms doubledFactor
#print axioms order3Factors
#print axioms tangentAtP
#print axioms sizeProduct
#print axioms periods
#print axioms oddResidues
end Orbit3457
