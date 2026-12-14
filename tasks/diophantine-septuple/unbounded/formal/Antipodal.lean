import Std
/- Mikita Aharodni, 13 December 2026.
   S4133. The two residues, a polynomial certificate in the zero disk,
   and an arithmetic consequence of two finite-group calculations.
   No group-order or rank calculation is assumed to be a Lean theorem. -/
namespace Antipodal
set_option maxHeartbeats 6000000
set_option maxRecDepth 10000

def input : List (Int × Int) :=
  [(-6713,4820),(-12404587884,9588301885),(-9747036,8089165),
   (283285860,1002165649),(3431235,6471332),(4820,6713)]
def factors : List Nat := [1177,6212,16863,7796,19008]
def reduceOK (m : Int) (t : List (Int × Int)) (r : List Nat) : Bool :=
  t.length == r.length &&
  (t.zip r).all fun ((a,b),c) => b % 139 != 0 && (a-b*c) % m == 0
def coeffs : List Nat := [4,65,96,44,12,104]
def sq (p : Nat) : Nat :=
  (List.range p).foldl (fun m u => m ||| (1 <<< ((u*u)%p))) 0
def residues (p : Nat) (xs : List Nat) : List Nat :=
  let s := sq p
  (List.range p).filter fun z => xs.all fun a => s.testBit ((1+a*z)%p)

theorem data : reduceOK 139 input coeffs = true ∧
    reduceOK 19321 input.tail factors = true := by decide +kernel

theorem classes : residues 139 coeffs = [0,12] ∧
    (sq 139).testBit 4 = true ∧ (sq 139).testBit 12 = false := by decide +kernel

def plus : List Nat → List Nat → List Nat
  | [], ys => ys
  | xs, [] => xs
  | x::xs, y::ys => (x+y)::plus xs ys

def times : List Nat → List Nat → List Nat
  | [], _ => []
  | x::xs, ys => plus (ys.map fun y => x*y) (0::times xs ys)

def modList (xs : List Nat) (m : Nat) := xs.map fun x => x%m
def F : List Nat := [1,12414,16946,6552,16352,17826]
def A : List Nat := [138,103,0,94,106,60,15,119,102,8,63,75,5,25,30,53]
def B : List Nat := [1,84,47,93,67,125,8,81,10,18,53,45,25]
def N : List Nat := [19043,15846,6950,5143,16958,11676,7923,2780,3475,1251,19043,139,6950,3197,14178,1251,6394,14595,17792,18626,973,6116,3475,7228,13900,17931,7784,12510,6255,10147,2809]
def G : List Nat := [1,48,126,99,9,113,91,3,102,20,112,133,34,90,57,133,115,57,70,129,75,41,117,106,123,0,133,98,72]

theorem quintic : modList (factors.foldl (fun f a => times f [1,a]) [1]) 19321 = F := by
  decide +kernel

theorem norm : modList (times A A) 19321 =
    modList (plus N (times F (times B B))) 19321 := by decide +kernel

theorem monomial : modList N 139 = List.replicate 30 0 ++ [29] := by decide +kernel

theorem inverse : modList ((times F (times G G)).take 29) 139 =
    1 :: List.replicate 28 0 := by decide +kernel

theorem obstruction : ((N.take 29).zipWith (fun a b => (a/139)*b)
    G.reverse).sum % 139 = 101 ∧ (29*61 : Nat)%139 = 101 := by decide +kernel

theorem orders (m : Int) (h127 : m % 5 = 0 → (2944 : Int) % 920 = 0)
    (h139 : 30*m % 150 = 0) : False := by
  omega

end Antipodal
#check Antipodal.data
#print axioms Antipodal.data
#check Antipodal.classes
#print axioms Antipodal.classes
#check Antipodal.quintic
#print axioms Antipodal.quintic
#check Antipodal.norm
#print axioms Antipodal.norm
#check Antipodal.monomial
#print axioms Antipodal.monomial
#check Antipodal.inverse
#print axioms Antipodal.inverse
#check Antipodal.obstruction
#print axioms Antipodal.obstruction
#check Antipodal.orders
#print axioms Antipodal.orders
