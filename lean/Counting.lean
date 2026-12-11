import Std

/- Numerical part of the carrier lemma.  All variables range over the
natural numbers, with no bound on cube dimension.  The inputs below are
exactly the numerical conclusions of the graph arguments in the paper. -/
namespace TreeCovers.Counting

/-- After marking the branching and support-adjacent vertices, j−z
vertices are grouped into paths and cycles. -/
structure Counts where
  k : Nat  -- cube dimension
  r : Nat  -- supports (one per leaf group)
  d : Nat  -- excess leaves beyond one per group
  b : Nat  -- edge coordinates touching occupied labels
  j : Nat  -- vertices outside the leaves and supports
  e : Nat  -- edges within J
  t : Nat  -- edges between J and the supports
  B : Nat  -- total degree excess above two in J
  z : Nat  -- marked vertices
  p : Nat  -- path components after marking
  a : Nat  -- simultaneous hitting parameter
  budget : k + 3 ≤ r + d + r + j
  coordinates : k = r + d + t + e + b
  leaves : d ≤ b
  degrees : B + 2*j = 2*e + t
  marks : z ≤ B + t
  endpoints : 2*p + t ≤ 2*z + B
  packing : j ≤ z + 4*a + 2*p
  emptyCore : a = 0 → j ≤ t
  /- If two maximal independent sets cannot be hit simultaneously and
  t=0, they form a complete bipartite graph. Domination gives the first
  two inequalities. Three vertices on each side force B ≥ 6. -/
  noPair : a = 1 → t = 0 → ∃ x y : Nat,
    j ≤ 3*x + B ∧ j ≤ 3*y + B ∧ (3 ≤ x → 3 ≤ y → 6 ≤ B)

private theorem small (q : Nat) : 4*(q+3) ≤ 2^(q+2) + 8 := by
  induction q with
  | zero => decide
  | succ q ih =>
    rw [show q.succ + 2 = (q+2)+1 by omega, Nat.pow_succ]
    omega

private theorem large (q a : Nat) (ha : 1 ≤ a) :
    4*a + 10*(q+5) ≤ 2^(q+4) * (a+1) + 26 := by
  induction q with
  | zero =>
    rw [show (2 : Nat) ^ (0 + 4) = 16 by decide]
    omega
  | succ q ih =>
    rw [show q.succ + 4 = (q+4)+1 by omega, Nat.pow_succ,
        Nat.mul_comm (2^(q+4)) 2, Nat.mul_assoc]
    omega

/-- The two inequalities from degree counting, valid in every case. -/
theorem degreeBudget (c : Counts) :
    3 + c.b ≤ c.r ∧ c.B + c.t + 2*(3+c.b) ≤ 2*c.r := by
  have := c.budget
  have h := c.coordinates
  have hd := c.degrees
  omega

/-- The exponential number of antipodal blocks suffices in every dimension. -/
theorem joinBound (c : Counts) :
    c.k + 1 ≤ 2^(c.r-1) * (c.a+1) := by
  obtain ⟨hr, hB⟩ := degreeBudget c
  have h0 := c.budget
  have h1 := c.leaves
  have h2 := c.marks
  have h3 := c.endpoints
  have h4 := c.packing
  have estimate : c.k + 1 + 26 + 7*c.b + 2*c.t ≤ 4*c.a + 10*c.r := by omega
  by_cases hempty : c.a = 0
  · have hj := c.emptyCore hempty
    have hs := small (c.r-3)
    rw [show c.r-3+2 = c.r-1 by omega] at hs
    rw [hempty, Nat.zero_add, Nat.mul_one]
    omega
  by_cases big : 5 ≤ c.r
  · have hl := large (c.r-5) c.a (by omega)
    rw [show c.r-5+4 = c.r-1 by omega] at hl
    omega
  by_cases three : c.r = 3
  · rw [three, show (2 : Nat) ^ (3-1) = 4 by decide]
    omega
  have four : c.r = 4 := by omega
  rw [four, show (2 : Nat) ^ (4-1) = 8 by decide]
  by_cases special : c.a = 1 ∧ c.t = 0
  · obtain ⟨x,y,hx,hy,hxy⟩ := c.noPair special.1 special.2
    have hj : c.j ≤ 8 := by
      apply Classical.byContradiction
      intro h
      have := hxy (by omega) (by omega)
      omega
    omega
  · omega

/-- Distinguish the strict inequality needed for filling a (k−1)-cycle. -/
theorem obstructionBelowRange (c : Counts) (hk : 0 < c.k) :
    c.k - 1 < 2^(c.r-1) * (c.a+1) - 1 := by
  have := joinBound c
  omega

theorem pathRemainder (p : Nat) : p ≤ 4*((p+1)/4) + 2 := by omega

theorem cycleRemainder (p : Nat) : p ≤ 4*((p+3)/4) := by omega

theorem cycleSlots (p h : Nat) (hp : 3 ≤ p) (hh : h = (p+3)/4) :
    (4*h ≤ p + 2 ∧ h ≤ 1 + ((p-3)+1)/4) ∨
    (p+3 = 4*h ∧ 2 ≤ h ∧ h ≤ 2 + ((p-5)+1)/4) := by omega

end TreeCovers.Counting
#print axioms TreeCovers.Counting.obstructionBelowRange
#print axioms TreeCovers.Counting.cycleSlots
