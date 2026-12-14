import Std
/-! The dyadic bound and finite last-division argument for the four covers.
    The local models, Kummer maps and completeness of the Selmer upper spaces
    are external. The matrix in the last step is used only on mask 849. -/
namespace Residual
open Lean.Grind
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

inductive Mask where
  | m561 | m769 | m849 | m4096
  deriving DecidableEq

def ram (i : Fin 3) : Nat := if i.val = 0 then 4 else 2
def discriminant (i : Fin 3) : Nat := if i.val = 0 then 36 else 12
def level (i : Fin 3) : Nat := 3 + discriminant i / 12
def threshold (i : Fin 3) : Nat := 1 + ram i * (9 - level i)

def xOrder (m : Mask) (i : Fin 3) : Int :=
  let v : Vector Int 3 := match m with
    | .m561 => #v[-4,-14,-6]
    | .m769 => #v[4,6,6]
    | .m849 => #v[-4,-6,-14]
    | .m4096 => #v[-4,-6,-12]
  v[i]

def logOrder (m : Mask) (i : Fin 3) : Nat :=
  let v : Vector Nat 3 := match m with
    | .m561 => #v[6,9,5]
    | .m769 => #v[6,5,5]
    | .m849 => #v[6,5,9]
    | .m4096 => #v[6,5,8]
  v[i]

theorem twelve_places (m : Mask) : ∀ i : Fin 3,
    level i ≤ 9 ∧ threshold i = (if i.val = 0 then 13 else 11) ∧
    xOrder m i ≠ 0 ∧ (xOrder m i).natAbs % 2 = 0 ∧
    logOrder m i = ram i + (xOrder m i).natAbs / 2 ∧
    logOrder m i < threshold i := by
  cases m <;> decide +kernel

/-- The arithmetic inputs here are the index bound (in multiplier form)
    and the valuation laws of the logarithm on the formal group.
    The value of depth at zero is irrelevant. -/
structure Formal (G : Type) [IntModule G] (i : Fin 3) where
  H : G → Prop
  depth : G → Nat
  index : ∃ c : Nat, c % 2 = 1 ∧ ∀ X, H ((c * 2^level i) • X)
  positive : ∀ X, H X → X ≠ 0 → 1 ≤ depth X
  unit : ∀ (c : Nat) X, c % 2 = 1 → H X → X ≠ 0 →
    c • X ≠ 0 ∧ depth (c • X) = depth X
  scale : ∀ (k : Nat) X, H X → X ≠ 0 →
    depth ((2^k : Nat) • X) = depth X + ram i * k

theorem formal_bound {G : Type} [IntModule G] {i : Fin 3} (F : Formal G i)
    {R X : G} (hr : F.H R) (nz : R ≠ 0) (hd : R = 512 • X) :
    threshold i ≤ F.depth R := by
  obtain ⟨c,odd,kill⟩ := F.index
  obtain ⟨hn,hu⟩ := F.unit c R odd hr nz
  have le : level i ≤ 9 := (twelve_places .m561 i).1
  have eq : c • R = (2^(9-level i) : Nat) • ((c * 2^level i) • X) := by
    rw [hd, ← NatModule.mul_nsmul, ← NatModule.mul_nsmul,
        Nat.mul_left_comm, ← Nat.pow_add, Nat.sub_add_cancel le]
  have hn' : (c * 2^level i) • X ≠ 0 := by
    intro h
    rw [eq, h, NatModule.nsmul_zero] at hn
    exact hn rfl
  rw [← hu, eq, F.scale _ _ (kill X) hn']
  exact Nat.add_le_add_right (F.positive _ (kill X) hn') _

/-- All twelve strict inequalities obstruct a ninth successive half. -/
theorem no_ninth {G : Type} [IntModule G] (m : Mask) (i : Fin 3)
    (F : Formal G i) (Q : G) (inside : F.H (2 • Q)) (nz : 2 • Q ≠ 0)
    (actual : F.depth (2 • Q) = logOrder m i) :
    ¬ ∃ X : G, 2 • Q = 512 • X := by
  rintro ⟨X,h⟩
  have b := formal_bound F inside nz h
  rw [actual] at b
  exact Nat.not_le_of_lt (twelve_places m i).2.2.2.2.2 b

-- Least significant bit first, for both global and local coordinates.
def word : Nat → List Nat → Nat
  | _, [] => 0
  | n, c :: cs => (if n % 2 = 1 then c else 0) ^^^ word (n/2) cs

def coordinates : Mask → List Nat
  | .m561 => [796681,403375834,33819156,404816928,33751296,999424,34439168]
  | .m769 => [70397569,68420722,70387336,34210048,409600,33849344,589824]
  | .m849 => [133129,2753274,34220564,34210048,409600,33849344,589824]
  | .m4096 => [59377673,436743374,463471648,34210048,409600,33849344,589824]

def localization : List Nat :=
  [53778496050,273827392448,92417476170,197658860914,237324402688,
   220192742091,246696613515,156569417074,18254659648,180406452416,
   273805213888,166431057728,18253611776,1049408,18254659648,18254659648,
   832,18254659584,166431032128,148176371776,54776562624,36507225856,
   18268295040,166431031488,148176371840,768,198656917696,198657969920,36508270720]

def columns : Mask → List Nat
  | .m561 => [64,198647716299,37651325322,149324732875,0,18254659584,768]
  | .m769 => [230589294400,245686626048,214482117632,148176372480,
              166431032064,148176371712,148176372480]
  | .m849 => [1048576,53756362752,37650276810,148176372480,
              166431032064,148176371712,148176372480]
  | .m4096 => [166429983488,17254464257,165429811659,148176372480,
               166431032064,148176371712,148176372480]

def torsion : Mask → List Nat
  | .m561 => [64,1048576,18253611008,180388626432]
  | .m769 => [832,14680064,99589554176,245685551104]
  | .m849 => [39627,1048576,99589554176,245685551104]
  | .m4096 => [39627,1048576,60934848512,148176371712]

def half : Mask → Nat
  | .m561 => 14337 ^^^ 0 ^^^ 37648072704
  | .m769 => 31864 ^^^ 13697024 ^^^ 118984015872
  | .m849 | .m4096 => 14529 ^^^ 2162688 ^^^ 0

def tangent : Mask → Nat
  | .m561 => 3211264
  | .m769 => 53757443128
  | .m849 => 53754200064
  | .m4096 => 18253611008

def qWord : Mask → Nat
  | .m561 => 16
  | _ => 72

def tWord : Mask → Nat
  | .m561 | .m4096 => 49
  | .m769 => 85
  | .m849 => 73

def gamma (m : Mask) : List Nat :=
  [0, tWord m, qWord m, qWord m ^^^ tWord m]

def W (m : Mask) : List Nat := (List.range 16).map fun t => word t (torsion m)

def hit (m : Mask) (a b : Bool) (u : Nat) : Bool :=
  (W m).contains (word u (columns m) ^^^ (if a then half m else 0) ^^^
    (if b then tangent m else 0))

/-- The first flag adds J and the second adds h. Empty rows are intentional. -/
def reps : Mask → Bool → Bool → List Nat
  | .m561, false, false => [0,32]
  | .m769, false, false => [0]
  | .m769, true, true => [96]
  | .m849, false, false => [0]
  | .m849, false, true => [32]
  | .m4096, false, false => [0,32]
  | .m4096, false, true => [80,112]
  | _, _, _ => []

def extras : Mask → List Nat
  | .m561 | .m849 => [32]
  | .m769 => [96]
  | .m4096 => [32,80,112]

def translates (m : Mask) (rs : List Nat) : List Nat :=
  rs.flatMap fun r => (gamma m).map fun g => r ^^^ g

theorem packet_columns (m : Mask) :
    (coordinates m).map (fun x => word x localization) = columns m ∧
    word 34484480 localization = 0 := by
  cases m <;> decide +kernel

theorem six_independent (m : Mask) : ∀ t : Fin 64,
    word t.val (torsion m ++ [half m, tangent m]) = 0 → t.val = 0 := by
  cases m <;> decide +kernel

theorem tangent_outside (m : Mask) : tangent m ∉ W m := by
  cases m <;> decide +kernel

/-- Exact, unfiltered preimages of W, h+W, J+W and J+h+W. -/
theorem four_cosets (m : Mask) (a b : Bool) : ∀ w : Fin 128,
    hit m a b w.val = (translates m (reps m a b)).contains w.val := by
  cases m <;> cases a <;> cases b <;> decide +kernel

theorem rep_types (m : Mask) (a b : Bool) : ∀ r : Fin 128,
    r.val ∈ reps m a b → (r.val = 0 ∧ a = false ∧ b = false) ∨ r.val ∈ extras m := by
  cases m <;> cases a <;> cases b <;> decide +kernel

theorem classify (m : Mask) (a b : Bool) (w : Fin 128)
    (h : hit m a b w.val = true) :
    (a = false ∧ b = false ∧ w.val ∈ gamma m) ∨
    ∃ r ∈ extras m, ∃ g ∈ gamma m, w.val = r ^^^ g := by
  rw [four_cosets, List.contains_iff_mem] at h
  obtain ⟨r, hr, h⟩ := List.mem_flatMap.mp h
  obtain ⟨g, hg, he⟩ := List.mem_map.mp h
  have small : r < 128 := by
    have H : (reps m a b).all (· < 128) = true := by
      cases m <;> cases a <;> cases b <;> decide
    exact of_decide_eq_true (List.all_eq_true.mp H _ hr)
  rcases rep_types m a b ⟨r,small⟩ hr with hz | hext
  · have eq : r = 0 := hz.1
    rw [eq, Nat.zero_xor] at he
    exact Or.inl ⟨hz.2.1,hz.2.2,he ▸ hg⟩
  · exact Or.inr ⟨r,hext,g,hg,he.symm⟩

-- The five universal codes occupy the correction coordinates above bit 7.
def universal : List Nat := [864256,34484480,409600,589824,33849344]
def pairing : List Nat := [0,0,24,4,4]

def correction : Mask → Nat → Nat
  | .m561, 32 => 3904
  | .m769, 96 => 134528
  | .m849, 32 | .m4096, 32 => 132224
  | .m4096, 80 => 3904
  | .m4096, 112 => 134080
  | _, _ => 0

def code : Mask → Nat → Nat
  | .m561, 32 => 12
  | .m769, 96 => 24
  | .m849, 32 | .m4096, 32 => 16
  | .m4096, 80 => 12
  | .m4096, 112 => 28
  | _, _ => 0

theorem scalar_words (m : Mask) : ∀ w : Fin 128, w.val ∈ extras m →
    word w.val (coordinates m) = 256 * correction m w.val ∧
    (word w.val (coordinates m) ^^^ word (code m w.val) universal) ∈ [0,34484480] := by
  cases m <;> decide +kernel

theorem paired_849 :
    word 32 (coordinates .m849) = word 16 universal ∧ word 16 pairing = 4 := by
  decide +kernel

variable {A G : Type} [IntModule A] [IntModule G]

/-- Global Kummer map κ, additive localization f, and local signature χ.
    The torsion input concerns only signatures of points of 2-power order.
    R denotes the chosen local preimage, including the extra half on 769. -/
structure Data (A G : Type) [IntModule A] [IntModule G] where
  mask : Mask
  κ : A → Fin 128
  kAdd : ∀ x y, (κ (x+y)).val = (κ x).val ^^^ (κ y).val
  lift : ∀ x y, κ x = κ y → ∃ z, x = y + 2 • z
  Q : A
  T : A
  q : (κ Q).val = qWord mask
  t : (κ T).val = tWord mask
  twoT : 2 • T = 0
  f : A → G
  add : ∀ x y, f (x+y) = f x + f y
  χ : G → Nat
  sigAdd : ∀ x y, χ (x+y) = χ x ^^^ χ y
  compatible : ∀ x, χ (f x) = word (κ x).val (columns mask)
  tors : ∀ (k : Nat) (x : G), (2^k : Nat) • x = 0 → χ x ∈ W mask
  J : G
  R : G
  twoJ : f Q = 2 • J
  halfWord : χ J = half mask
  rWord : χ R = tangent mask

theorem map_scale (P : Data A G) (k : Nat) (X : A) :
    P.f (k • X) = k • P.f X := by
  induction k with
  | zero =>
    have h := P.add 0 0
    rw [AddCommMonoid.add_zero] at h
    rw [NatModule.zero_nsmul, NatModule.zero_nsmul]
    grind
  | succ k ih => rw [NatModule.add_one_nsmul, P.add, ih, NatModule.add_one_nsmul]

theorem sig_neg (P : Data A G) (X : G) : P.χ (-X) = P.χ X := by
  have zero := P.sigAdd 0 0
  rw [AddCommMonoid.add_zero, Nat.xor_self] at zero
  have h := P.sigAdd (-X) X
  rw [AddCommGroup.neg_add_cancel, zero] at h
  have he := congrArg (· ^^^ P.χ X) h
  simpa [Nat.xor_assoc] using he.symm

theorem sig_scale (P : Data A G) (k : Nat) (X : G) :
    P.χ ((2^k : Nat) • X) = if k = 0 then P.χ X else 0 := by
  cases k with
  | zero => rw [Nat.pow_zero, NatModule.one_nsmul]; rfl
  | succ k =>
    rw [Nat.pow_succ, Nat.mul_comm, NatModule.mul_nsmul,
        show 2 • ((2^k : Nat) • X) = (2^k : Nat) • X + (2^k : Nat) • X by grind,
        P.sigAdd, Nat.xor_self]
    rfl

theorem same_power (P : Data A G) (k : Nat) (X Y : G)
    (h : (2^k : Nat) • X = (2^k : Nat) • Y) :
    (P.χ X ^^^ P.χ Y) ∈ W P.mask := by
  have hz : (2^k : Nat) • (X - Y) = 0 := by
    rw [← IntModule.zsmul_natCast_eq_nsmul, IntModule.zsmul_sub,
        IntModule.zsmul_natCast_eq_nsmul, IntModule.zsmul_natCast_eq_nsmul, h,
        AddCommGroup.sub_self]
  have hw := P.tors k _ hz
  rwa [AddCommGroup.sub_eq_add_neg, P.sigAdd, sig_neg] at hw

theorem split_power (j n : Nat) (h : j ≤ n) (X : G) :
    (2^n : Nat) • X = (2^j : Nat) • ((2^(n-j) : Nat) • X) := by
  rw [← NatModule.mul_nsmul, ← Nat.pow_add, Nat.add_sub_of_le h]

/-- A longer division would force h into W. -/
theorem depth_bound (P : Data A G) (j n : Nat) (X : G)
    (h : (2^j : Nat) • X = (2^n : Nat) • P.R) : j ≤ n := by
  by_cases le : j ≤ n
  · exact le
  have gt : n ≤ j := by omega
  rw [split_power n j gt] at h
  have hs := same_power P n _ _ h
  rw [sig_scale, ite_eq_right (by omega : j - n ≠ 0), Nat.zero_xor, P.rWord] at hs
  exact False.elim (tangent_outside _ hs)

theorem local_coset (P : Data A G) (j n : Nat) (X : G)
    (h : (2^j : Nat) • X = (2^n : Nat) • P.R) :
    (P.χ X ^^^ (if j = n then tangent P.mask else 0)) ∈ W P.mask := by
  have le := depth_bound P j n X h
  rw [split_power j n le] at h
  have hs := same_power P j _ _ h
  rw [sig_scale, P.rWord] at hs
  by_cases eq : j = n
  · simpa [eq] using hs
  · simpa [eq,show n - j ≠ 0 by omega] using hs

def divides (k : Nat) (I : A) : Prop := ∃ D, I = (2^k : Nat) • D

theorem last_index (p : Nat → Prop) (s n : Nat) (start : p s)
    (stop : ¬p (n+1)) (le : s ≤ n) :
    ∃ j, s ≤ j ∧ j ≤ n ∧ p j ∧ ¬p (j+1) := by
  induction n with
  | zero =>
    have eq : s = 0 := by omega
    subst s
    exact ⟨0, Nat.le_refl _, Nat.le_refl _, start, stop⟩
  | succ n ih =>
    by_cases next : p (n+1)
    · exact ⟨n+1,le,Nat.le_refl _,next,stop⟩
    · have lt : s ≠ n+1 := fun e => next (e ▸ start)
      obtain ⟨j,hj,hk,hp,hn⟩ := ih next (by omega)
      exact ⟨j,hj,by omega,hp,hn⟩

theorem maximal_division (P : Data A G) {I : A} {s n : Nat}
    (start : divides s I) (disk : P.f I = (2^n : Nat) • P.R) :
    ∃ (j : Nat) (D : A), s ≤ j ∧ j ≤ n ∧ I = (2^j : Nat) • D ∧ ¬divides (j+1) I := by
  have cap (k : Nat) (hd : divides k I) : k ≤ n := by
    obtain ⟨X,hX⟩ := hd
    rw [hX, map_scale] at disk
    exact depth_bound P k n _ disk
  have stop : ¬divides (n+1) I := fun h => Nat.not_succ_le_self n (cap _ h)
  obtain ⟨j,hj,hk,⟨D,hD⟩,hne⟩ :=
    last_index (fun k => divides k I) s n start stop (cap _ start)
  exact ⟨j,D,hj,hk,hD,hne⟩

theorem kzero (P : Data A G) : (P.κ 0).val = 0 := by
  have h := P.kAdd 0 0
  rwa [AddCommMonoid.add_zero, Nat.xor_self] at h

theorem gamma_point (P : Data A G) {g : Nat} (hg : g ∈ gamma P.mask) :
    ∃ Y : A, (P.κ Y).val = g := by
  simp only [gamma, List.mem_cons, List.not_mem_nil, or_false] at hg
  rcases hg with h | h | h | h
  · exact ⟨0, (kzero P).trans h.symm⟩
  · exact ⟨P.T, P.t.trans h.symm⟩
  · exact ⟨P.Q, P.q.trans h.symm⟩
  · exact ⟨P.Q + P.T, by rw [P.kAdd, P.q, P.t, h]⟩

/-- Translate an actual global class by a global representative of Γ. -/
theorem translate (P : Data A G) (X : A)
    (h : ∃ r ∈ extras P.mask, ∃ g ∈ gamma P.mask, (P.κ X).val = r ^^^ g) :
    ∃ Z, (P.κ Z).val ∈ extras P.mask := by
  obtain ⟨r,hr,g,hg,hw⟩ := h
  obtain ⟨Y,hY⟩ := gamma_point P hg
  exact ⟨X + Y, by rwa [P.kAdd, hw, hY, Nat.xor_assoc, Nat.xor_self, Nat.xor_zero]⟩

theorem kill_T (P : Data A G) (j : Nat) (hj : 1 ≤ j) :
    (2^j : Nat) • P.T = 0 := by
  cases j with
  | zero => omega
  | succ k => rw [Nat.pow_succ, NatModule.mul_nsmul, P.twoT, NatModule.nsmul_zero]

/-- At the last global division, 0 and the word of T are impossible.
    The two other Γ words leave a translated double. -/
theorem last_gamma (P : Data A G) {I D : A} {j : Nat} (hj : 1 ≤ j)
    (hd : I = (2^j : Nat) • D) (last : ¬divides (j+1) I)
    (hg : (P.κ D).val ∈ gamma P.mask) :
    ∃ B, I = (2^j : Nat) • (P.Q + 2 • B) := by
  simp only [gamma, List.mem_cons, List.not_mem_nil, or_false] at hg
  rcases hg with h | h | h | h
  · obtain ⟨C,hC⟩ := P.lift D 0 (Fin.ext (h.trans (kzero P).symm))
    exact False.elim (last ⟨C, by rw [hd, hC, AddCommMonoid.zero_add,
      Nat.pow_succ, NatModule.mul_nsmul]⟩)
  · obtain ⟨C,hC⟩ := P.lift D P.T (Fin.ext (h.trans P.t.symm))
    exact False.elim (last ⟨C, by rw [hd, hC, NatModule.nsmul_add, kill_T P _ hj,
      AddCommMonoid.zero_add, Nat.pow_succ, NatModule.mul_nsmul]⟩)
  · obtain ⟨B,hB⟩ := P.lift D P.Q (Fin.ext (h.trans P.q.symm))
    exact ⟨B, by rw [hd, hB]⟩
  · have eq : P.κ D = P.κ (P.Q + P.T) := Fin.ext (by rw [P.kAdd, P.q, P.t, h])
    obtain ⟨B,hB⟩ := P.lift _ _ eq
    refine ⟨B, ?_⟩
    rw [hd, hB, NatModule.nsmul_add, NatModule.nsmul_add, kill_T P _ hj,
        AddCommMonoid.add_zero, NatModule.nsmul_add]

theorem first_coset (P : Data A G) {I D : A} {j n : Nat}
    (hd : I = (2^j : Nat) • D) (disk : P.f I = (2^n : Nat) • P.R) :
    hit P.mask false (decide (j = n)) (P.κ D).val = true := by
  rw [hd, map_scale] at disk
  have hw := local_coset P j n _ disk
  rw [P.compatible] at hw
  simpa [hit, List.contains_iff_mem] using hw

theorem second_coset (P : Data A G) {I B : A} {j n : Nat}
    (hb : I = (2^j : Nat) • (P.Q + 2 • B)) (disk : P.f I = (2^n : Nat) • P.R) :
    hit P.mask true (decide (j + 1 = n)) (P.κ B).val = true := by
  have eq : (2^(j+1) : Nat) • (P.f B + P.J) = (2^n : Nat) • P.R := by
    rw [← disk, hb, map_scale, P.add, P.twoJ, map_scale,
        Nat.pow_succ, NatModule.mul_nsmul, NatModule.nsmul_add, AddCommMonoid.add_comm]
  have hw := local_coset P (j+1) n _ eq
  rw [P.sigAdd, P.compatible, P.halfWord] at hw
  simpa [hit, List.contains_iff_mem] using hw

/-- A noncentral disk and one global half already force an extra
    global class. No pairing hypothesis is used in this theorem. -/
theorem residual_class (P : Data A G) {I : A} {s n : Nat} (pos : 1 ≤ s)
    (start : divides s I) (disk : P.f I = (2^n : Nat) • P.R) :
    ∃ X, (P.κ X).val ∈ extras P.mask := by
  obtain ⟨j,D,hs,_,hd,last⟩ := maximal_division P start disk
  have hdword := first_coset P hd disk
  rcases classify _ _ _ _ hdword with hg | hex
  · obtain ⟨B,hB⟩ := last_gamma P (Nat.le_trans pos hs) hd last hg.2.2
    have hbword := second_coset P hB disk
    rcases classify _ _ _ _ hbword with impossible | ex
    · exact False.elim (Bool.noConfusion impossible.1)
    · exact translate P B ex
  · exact translate P D hex

def remaining : Mask → List Nat
  | .m849 => []
  | m => extras m

/-- Only the 849 pairing is used. A matching universal representative
    of an actual global class has zero row. The displayed equality of
    representatives suffices, even without adding the trivial relation. -/
def filter849 (P : Data A G) : Prop :=
  P.mask = .m849 → ∀ (X : A) (c : Fin 32),
    word (P.κ X).val (coordinates .m849) = word c.val universal →
    word c.val pairing = 0

theorem filtered_class (P : Data A G) {I : A} {s n : Nat} (pos : 1 ≤ s)
    (start : divides s I) (disk : P.f I = (2^n : Nat) • P.R) (pair : filter849 P) :
    ∃ X, (P.κ X).val ∈ remaining P.mask := by
  obtain ⟨X,hX⟩ := residual_class P pos start disk
  refine ⟨X, ?_⟩
  cases eq : P.mask with
  | m561 | m769 | m4096 => rw [eq] at hX; exact hX
  | m849 =>
    rw [eq] at hX
    have hw : (P.κ X).val = 32 := by simpa [extras] using hX
    have bad : word 16 pairing = 0 := pair eq X ⟨16,by decide⟩ (by rw [hw]; exact paired_849.1)
    rw [paired_849.2] at bad
    contradiction

#print axioms twelve_places
#print axioms formal_bound
#print axioms no_ninth
#print axioms packet_columns
#print axioms six_independent
#print axioms tangent_outside
#print axioms four_cosets
#print axioms rep_types
#print axioms classify
#print axioms scalar_words
#print axioms paired_849
#print axioms map_scale
#print axioms sig_neg
#print axioms sig_scale
#print axioms same_power
#print axioms split_power
#print axioms depth_bound
#print axioms local_coset
#print axioms last_index
#print axioms maximal_division
#print axioms kzero
#print axioms gamma_point
#print axioms translate
#print axioms kill_T
#print axioms last_gamma
#print axioms first_coset
#print axioms second_coset
#print axioms residual_class
#print axioms filtered_class
end Residual
