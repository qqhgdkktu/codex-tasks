import Std

/- Mikita Aharodni, 13 December 2026.
   The rational identities and finite slope tables in the S3457 calculation.
   The CRT enumeration and the Euclidean covering lemma are separate. -/
namespace S3457
set_option maxHeartbeats 15000000
set_option maxRecDepth 8000

theorem chart (x r s w : Rat) (h : w^2=1+5*x/9)
    (ht : r*(w+1)=s*(w-1)) : 5*x*(s-r)^2=36*r*s := by
  have ha : w*(s-r)=s+r := by grind
  have hb : (1+5*x/9)*(s-r)^2=(s+r)^2 := by
    rw [← h, show w^2*(s-r)^2=(w*(s-r))^2 by grind only,ha]
  grind

theorem cleared (A B x r s t : Rat)
    (h : 5*x*(s-r)^2=36*r*s) (ht : B*t^2=B+A*x) :
    (5*B*(s-r))^2+180*A*B*r*s=(5*B*(s-r)*t)^2 := by
  rw [show (5*B*(s-r)*t)^2=25*B*(s-r)^2*(B*t^2) by grind only,ht]
  grind

def inputs : List (Int × Int) :=
  [(-181808800736923360,103234096766200689),(-55,36),(-27,20),
   (1472041960599823717,3004892616524890580),(5,9),
   (16496323485300585792,29072855521122340205)]

def bits (p : Nat) : Nat :=
  (List.range p).foldl (fun m u => m ||| (1 <<< ((u*u)%p))) 0

def slopes (p : Nat) : List Nat :=
  let sq := bits p
  let forms := inputs.map fun (a,b) => (((5*b)^2 % (p:Int)).toNat, ((180*a*b) % (p:Int)).toNat)
  (List.range p).filter fun z => z != 0 &&
    forms.all fun (u,v) => sq.testBit ((u*((z-1)^2)+v*z)%p)

theorem table_11 : slopes 11 = [] := by decide +kernel
theorem table_13 : slopes 13 = [] := by decide +kernel
theorem table_31 : slopes 31 = [] := by decide +kernel
theorem table_37 : slopes 37 = [] := by decide +kernel
theorem table_59 : slopes 59 = [] := by decide +kernel
theorem table_73 : slopes 73 = [] := by decide +kernel
theorem table_239 : slopes 239 = [] := by decide +kernel
theorem table_229 : slopes 229 = [50,76,142,226] := by decide +kernel
theorem table_359 : slopes 359 = [32,101,181,237,240,256] := by decide +kernel
theorem table_307 : slopes 307 = [11,28,73,143,190,286] := by decide +kernel
theorem table_397 : slopes 397 = [46,99,164,172,230,271,367,393] := by decide +kernel
theorem table_571 : slopes 571 = [78,134,255,365,388,413,468,473,487,537] := by decide +kernel
theorem table_599 : slopes 599 = [28,107,108,126,270,282,290,308,335,399,538,596] := by decide +kernel
theorem table_103 : slopes 103 = [49,82] := by decide +kernel
theorem table_71 : slopes 71 = [47,68] := by decide +kernel
theorem table_199 : slopes 199 = [18,174,188,191] := by decide +kernel
theorem table_191 : slopes 191 = [106,159,182,185] := by decide +kernel
theorem table_151 : slopes 151 = [7,50,108,148] := by decide +kernel
theorem table_109 : slopes 109 = [3,68,73,101] := by decide +kernel
theorem table_107 : slopes 107 = [42,79,95,98] := by decide +kernel

end S3457
#check S3457.chart
#print axioms S3457.chart
#check S3457.cleared
#print axioms S3457.cleared
#check S3457.table_11
#print axioms S3457.table_11
#check S3457.table_13
#print axioms S3457.table_13
#check S3457.table_31
#print axioms S3457.table_31
#check S3457.table_37
#print axioms S3457.table_37
#check S3457.table_59
#print axioms S3457.table_59
#check S3457.table_73
#print axioms S3457.table_73
#check S3457.table_239
#print axioms S3457.table_239
#check S3457.table_229
#print axioms S3457.table_229
#check S3457.table_359
#print axioms S3457.table_359
#check S3457.table_307
#print axioms S3457.table_307
#check S3457.table_397
#print axioms S3457.table_397
#check S3457.table_571
#print axioms S3457.table_571
#check S3457.table_599
#print axioms S3457.table_599
#check S3457.table_103
#print axioms S3457.table_103
#check S3457.table_71
#print axioms S3457.table_71
#check S3457.table_199
#print axioms S3457.table_199
#check S3457.table_191
#print axioms S3457.table_191
#check S3457.table_151
#print axioms S3457.table_151
#check S3457.table_109
#print axioms S3457.table_109
#check S3457.table_107
#print axioms S3457.table_107
