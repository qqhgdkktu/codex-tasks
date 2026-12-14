import Std
/- The eight prefixes emitted by the nine-vertex search.
The bit numbered j*(j-1)/2+i represents edge i-j, for i < j.
The computation here does not establish exhaustiveness of the search. -/
namespace TreeCovers.Terminal

structure Case where
  trees : List Nat
  x : Nat
  y : Nat
  z : Nat
  w : Nat
  v : Nat

def edge (t a b : Nat) : Nat :=
  let j := max a b
  if t.testBit (j * (j-1) / 2 + min a b) then 1 else 0

def quad (c : Case) (t : Nat) : Nat :=
  edge t c.x c.y + edge t c.x c.z + edge t c.x c.w +
  edge t c.y c.z + edge t c.y c.w + edge t c.z c.w

def five (c : Case) (t : Nat) : Nat :=
  quad c t + edge t c.x c.v + edge t c.y c.v + edge t c.z c.v + edge t c.w c.v

def good (c : Case) : Bool :=
  let vs := [c.x, c.y, c.z, c.w, c.v]
  decide (vs.Nodup ∧ c.trees.length = 5) && vs.all (· < 9) &&
  c.trees.all (fun t => quad c t < 3 && edge t c.x c.v == 0 && edge t c.y c.v == 0)

/-- Three demands which every completion must meet. -/
def meets (c : Case) (ts : List Nat) : Prop :=
  (∃ t ∈ ts, 3 ≤ quad c t) ∧ (∃ t ∈ ts, edge t c.x c.v = 1) ∧
  (∃ t ∈ ts, edge t c.y c.v = 1)

theorem fork (c : Case) (ok : good c = true) (t : Nat)
    (forest : five c t ≤ 4) : ¬ meets c (t :: c.trees) := by
  simp only [good, Bool.and_eq_true, List.all_eq_true, decide_eq_true_eq,
    beq_iff_eq] at ok
  have old := ok.2
  rintro ⟨⟨a,ha,qa⟩,⟨b,hb,xb⟩,⟨d,hd,yd⟩⟩
  have eqA : a = t := by
    rcases List.mem_cons.mp ha with e|e
    · exact e
    · have h := (old a e).1.1
      omega
  have eqB : b = t := by
    rcases List.mem_cons.mp hb with e|e
    · exact e
    · have h := (old b e).1.2
      omega
  have eqD : d = t := by
    rcases List.mem_cons.mp hd with e|e
    · exact e
    · have h := (old d e).2
      omega
  subst a b d
  unfold five at forest
  omega

def cases9 : List Case := [
  ⟨[270566549, 1083193602, 4430151808, 55297712648, 4332798036], 3, 5, 1, 4, 7⟩,
  ⟨[270566549, 1083193602, 4430151808, 55297712648, 8674871848], 1, 4, 3, 5, 7⟩,
  ⟨[270566549, 1083193602, 17214390400, 34523324936, 4865474644], 3, 5, 1, 4, 8⟩,
  ⟨[270566549, 1083193602, 17214390400, 34523324936, 10805578280], 1, 4, 3, 5, 8⟩,
  ⟨[270566549, 1141913858, 4430151808, 20954751496, 4332798036], 2, 8, 1, 4, 7⟩,
  ⟨[270566549, 1141913858, 4430151808, 20954751496, 60674801954], 1, 4, 3, 5, 7⟩,
  ⟨[270566549, 1141913858, 4490018944, 38118105608, 4299767892], 2, 8, 1, 4, 6⟩,
  ⟨[270566549, 1141913858, 4490018944, 38118105608, 60666544418], 1, 4, 3, 5, 6⟩]

set_option maxHeartbeats 1000000 in
theorem certificates : cases9.all good = true := by decide +kernel

/-- Each prefix fails for every sixth graph whose restriction to
these five vertices has at most four edges. This includes all trees. -/
theorem noSixth (c : Case) (hc : c ∈ cases9) (t : Nat) (hf : five c t ≤ 4) :
    ¬ meets c (t :: c.trees) :=
  fork c (List.all_eq_true.mp certificates c hc) t hf

end TreeCovers.Terminal
#print axioms TreeCovers.Terminal.noSixth
