import Std
set_option maxHeartbeats 1500000
/- The final linear congruences for the additional orbits.
   All geometric, sieve and height inputs appear as hypotheses or constants. -/
namespace S3457.Quadratic

theorem orbit3 (a b c : Nat)
    (ha : a < 83) (hb : b < 83) (hc : c < 83)
    (h₁ : (75*a + 77*b) % 83 = 1)
    (h₂ : (46*a + 23*b) % 83 = 0)
    (h₃ : (76*c) % 83 = 1)
    (equal : (2*a*42 + b*70 + 2*27) % 83 = (b*(42+72) + 4*c*1 + 74) % 83) : False := by
  have inv₁ : (21 * ((75*a + 77*b) % 83) + 56 * ((46*a + 23*b) % 83)) % 83 = a := by
    clear equal hc h₃
    omega
  have inv₂ : (41 * ((75*a + 77*b) % 83) + 36 * ((46*a + 23*b) % 83)) % 83 = b := by
    clear equal hc h₃ inv₁
    omega
  have inv₃ : (71 * ((76*c) % 83)) % 83 = c := by
    clear equal h₁ h₂ inv₁ inv₂ ha hb
    omega
  rw [h₁,h₂] at inv₁ inv₂
  rw [h₃] at inv₃
  have ca : a = 21 := inv₁.symm
  have cb : b = 41 := inv₂.symm
  have cc : c = 71 := inv₃.symm
  rw [ca,cb,cc] at equal
  revert equal
  decide

theorem residue3 :
    (2*21*42 + 41*70 + 2*27 + 1000*83 - (41*(42+72) + 4*71*1 + 74)) % 83
    = 71 ∧ 71 % 83 ≠ 0 := by decide

#print axioms orbit3
#print axioms residue3
#check orbit3

theorem orbit7 (a b c : Nat)
    (ha : a < 101) (hb : b < 101) (hc : c < 101)
    (h₁ : (16*a + 38*b) % 101 = 1)
    (h₂ : (64*a + 65*b) % 101 = 0)
    (h₃ : (7*c) % 101 = 1)
    (equal : (2*a*80 + b*17 + 2*90) % 101 = (b*(80+90) + 4*c*24 + 45) % 101) : False := by
  have inv₁ : (81 * ((16*a + 38*b) % 101) + 35 * ((64*a + 65*b) % 101)) % 101 = a := by
    clear equal hc h₃
    omega
  have inv₂ : (43 * ((16*a + 38*b) % 101) + 65 * ((64*a + 65*b) % 101)) % 101 = b := by
    clear equal hc h₃ inv₁
    omega
  have inv₃ : (29 * ((7*c) % 101)) % 101 = c := by
    clear equal h₁ h₂ inv₁ inv₂ ha hb
    omega
  rw [h₁,h₂] at inv₁ inv₂
  rw [h₃] at inv₃
  have ca : a = 81 := inv₁.symm
  have cb : b = 43 := inv₂.symm
  have cc : c = 29 := inv₃.symm
  rw [ca,cb,cc] at equal
  revert equal
  decide

theorem residue7 :
    (2*81*80 + 43*17 + 2*90 + 1000*101 - (43*(80+90) + 4*29*24 + 45)) % 101
    = 96 ∧ 96 % 101 ≠ 0 := by decide

#print axioms orbit7
#print axioms residue7
#check orbit7

theorem orbit9 (a b c : Nat)
    (ha : a < 83) (hb : b < 83) (hc : c < 83)
    (h₁ : (34*a + 22*b) % 83 = 1)
    (h₂ : (30*a + 11*b) % 83 = 0)
    (h₃ : (76*c) % 83 = 1)
    (equal : (2*a*66 + b*58 + 2*27) % 83 = (b*(66+57) + 4*c*1 + 76) % 83) : False := by
  have inv₁ : (67 * ((34*a + 22*b) % 83) + 32 * ((30*a + 11*b) % 83)) % 83 = a := by
    clear equal hc h₃
    omega
  have inv₂ : (21 * ((34*a + 22*b) % 83) + 26 * ((30*a + 11*b) % 83)) % 83 = b := by
    clear equal hc h₃ inv₁
    omega
  have inv₃ : (71 * ((76*c) % 83)) % 83 = c := by
    clear equal h₁ h₂ inv₁ inv₂ ha hb
    omega
  rw [h₁,h₂] at inv₁ inv₂
  rw [h₃] at inv₃
  have ca : a = 67 := inv₁.symm
  have cb : b = 21 := inv₂.symm
  have cc : c = 71 := inv₃.symm
  rw [ca,cb,cc] at equal
  revert equal
  decide

theorem residue9 :
    (2*67*66 + 21*58 + 2*27 + 1000*83 - (21*(66+57) + 4*71*1 + 76)) % 83
    = 35 ∧ 35 % 83 ≠ 0 := by decide

#print axioms orbit9
#print axioms residue9
#check orbit9

theorem orbit11 (a b c : Nat)
    (ha : a < 83) (hb : b < 83) (hc : c < 83)
    (h₁ : (51*a + 0*b) % 83 = 1)
    (h₂ : (20*a + 18*b) % 83 = 0)
    (h₃ : (76*c) % 83 = 1)
    (equal : (2*a*49 + b*56 + 2*27) % 83 = (b*(49+47) + 4*c*1 + 37) % 83) : False := by
  have inv₁ : (70 * ((51*a + 0*b) % 83) + 0 * ((20*a + 18*b) % 83)) % 83 = a := by
    clear equal hc h₃
    omega
  have inv₂ : (79 * ((51*a + 0*b) % 83) + 60 * ((20*a + 18*b) % 83)) % 83 = b := by
    clear equal hc h₃ inv₁
    omega
  have inv₃ : (71 * ((76*c) % 83)) % 83 = c := by
    clear equal h₁ h₂ inv₁ inv₂ ha hb
    omega
  rw [h₁,h₂] at inv₁ inv₂
  rw [h₃] at inv₃
  have ca : a = 70 := inv₁.symm
  have cb : b = 79 := inv₂.symm
  have cc : c = 71 := inv₃.symm
  rw [ca,cb,cc] at equal
  revert equal
  decide

theorem residue11 :
    (2*70*49 + 79*56 + 2*27 + 1000*83 - (79*(49+47) + 4*71*1 + 37)) % 83
    = 30 ∧ 30 % 83 ≠ 0 := by decide

#print axioms orbit11
#print axioms residue11
#check orbit11

end S3457.Quadratic
