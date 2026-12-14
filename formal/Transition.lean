import Std

/- Mikita Aharodni, 14 December 2026.
   The rational three-use certificate, cleared of denominators.
   Words use binary order 000, ..., 111. W is the transpose of Z. -/
namespace Depolarizing.Transition

set_option maxHeartbeats 4000000
set_option maxRecDepth 8192

abbrev Mat := Nat → Nat → Int
abbrev Vec := Nat → Int
def sum8 (f : Vec) : Int := f 0 + f 1 + f 2 + f 3 + f 4 + f 5 + f 6 + f 7
def dot (x y : Vec) := sum8 (fun i => x i * y i)
def n : Int := 100000000000000000000
def u : Vec := fun i => [0, n, n, 0, n, 0, 0, 9639629766787056267].getD i 0
def v : Vec := fun i => [-6970330861598078667, 0, 0, n, 0, n, n, 0].getD i 0
def w : Mat := fun i j =>
  let rows : List (List Int) := [
    [0, -2161264190416513214, -2161264190416513214, 0, -2161264190416513214, 0, 0, -152984424090422560],
    [9848256803990269848, 0, 0, -659383067471277588, 0, -659383067471277588, -1284563142508705450, 0],
    [9848256803990269848, 0, 0, -659383067471277588, 0, -1284563142508705450, -659383067471277588, 0],
    [0, 40592135614820624634, 40592135614820624634, 0, -6250132504505424813, 0, 0, 4151803711411078242],
    [9848256803990269848, 0, 0, -1284563142508705450, 0, -659383067471277588, -659383067471277588, 0],
    [0, 40592135614820624634, -6250132504505424813, 0, 40592135614820624634, 0, 0, 4151803711411078242],
    [0, -6250132504505424813, 40592135614820624634, 0, 40592135614820624634, 0, 0, 4151803711411078242],
    [-5464787312263889110, 0, 0, 41892278603551283602, 0, 41892278603551283602, 41892278603551283602, 0]]
  ((rows.getD i []).getD j 0)

def qNum : Int := 22139222157712458061741315580171
def qDen : Int := 10^32
def p : Int := 52860777842287541938258684419829
def d : Int := 75000000000000000000000000000000
def s : Int := (2*d)^3

def site (h : Nat) (m : Mat) : Mat := fun i j =>
  if ((i ^^^ j) &&& h) == 0 then
    (d+p) * m i j + (d-p) * m (i ^^^ h) (j ^^^ h)
  else 2*p * m i j

def image (x y : Vec) : Mat := site 4 (site 2 (site 1 (fun i j => x i * y j)))
def gain := sum8 fun i => sum8 fun j => w i j * image v u i j
def gram : Mat := fun i j => sum8 fun k => w i k * w j k + w k i * w k j
def cost := sum8 fun i => sum8 fun j => image u u i j * gram i j

theorem visibility : 0 < p ∧ p < d ∧ 3*qDen*p = (3*qDen - 4*qNum)*d := by
  decide +kernel

theorem rays : dot u v = 0 ∧ 0 < dot u u ∧ 0 < dot v v := by
  decide +kernel

theorem gain_value :
    gain = 5070698805204024741066210106498071678088097378722828811803922590249077504032125010252301366814988216115745239940075469771496506405417095697920129545217486080 := by
  decide +kernel

theorem cost_value :
    cost = 507069880520402474107035125467111174933499242949442748112511239022341062778078085735535913030024663856330799321304447813871836410345521062165448901095173971200000000000000000000 := by
  decide +kernel

theorem strict_transition :
    0 < s * dot v v * cost ∧ s * dot v v * cost < 2 * gain^2 := by
  rw [cost_value, gain_value]
  decide +kernel

theorem margin_bounds :
    let b := s * dot v v * cost
    2 * 15532 * b < 10^36 * (2 * gain^2 - b) ∧
    10^36 * (2 * gain^2 - b) < 2 * 15533 * b := by
  rw [cost_value, gain_value]
  decide +kernel

#print axioms visibility
#print axioms rays
#print axioms gain_value
#print axioms cost_value
#print axioms strict_transition
#print axioms margin_bounds
end Depolarizing.Transition
