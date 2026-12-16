import Std
/- Mikita Aharodni. The six local rows are computed by descent.py. -/
namespace S3457.Cups
def combine (rows : List Nat) (mask : Nat) : Nat :=
  (rows.zipIdx).foldl (fun v r => if mask.testBit r.2 then v ^^^ r.1 else v) 0
def basis : List Nat := [1,2,4,8,16,32]
def rows0 : List Nat := [7, 22, 33, 11, 57, 18]
def masks0 : List Nat := [60, 31, 34, 43, 63, 56]
theorem spans0 : masks0.map (combine rows0) = basis := by decide +kernel
#print axioms spans0
def rows1 : List Nat := [22, 1, 4, 51, 56, 62]
def masks1 : List Nat := [2, 52, 4, 46, 49, 15]
theorem spans1 : masks1.map (combine rows1) = basis := by decide +kernel
#print axioms spans1
def rows2 : List Nat := [1, 6, 22, 11, 62, 45]
def masks2 : List Nat := [1, 55, 53, 62, 6, 42]
theorem spans2 : masks2.map (combine rows2) = basis := by decide +kernel
#print axioms spans2
def rows3 : List Nat := [40, 4, 22, 43, 20, 9]
def masks3 : List Nat := [29, 20, 2, 61, 18, 60]
theorem spans3 : masks3.map (combine rows3) = basis := by decide +kernel
#print axioms spans3
def rows4 : List Nat := [1, 22, 33, 6, 51, 29]
def masks4 : List Nat := [1, 30, 22, 61, 10, 5]
theorem spans4 : masks4.map (combine rows4) = basis := by decide +kernel
#print axioms spans4
def rows5 : List Nat := [8, 26, 2, 51, 36, 6]
def masks5 : List Nat := [63, 4, 36, 1, 7, 52]
theorem spans5 : masks5.map (combine rows5) = basis := by decide +kernel
#print axioms spans5
def rows6 : List Nat := [32, 22, 45, 4, 51, 11]
def masks6 : List Nat := [27, 45, 8, 22, 39, 1]
theorem spans6 : masks6.map (combine rows6) = basis := by decide +kernel
#print axioms spans6
def rows7 : List Nat := [7, 43, 6, 16, 57, 9]
def masks7 : List Nat := [5, 26, 30, 37, 8, 56]
theorem spans7 : masks7.map (combine rows7) = basis := by decide +kernel
#print axioms spans7
def rows8 : List Nat := [22, 45, 56, 36, 63, 33]
def masks8 : List Nat := [59, 60, 19, 49, 46, 27]
theorem spans8 : masks8.map (combine rows8) = basis := by decide +kernel
#print axioms spans8
def rows9 : List Nat := [26, 7, 45, 6, 40, 33]
def masks9 : List Nat := [10, 22, 30, 58, 45, 42]
theorem spans9 : masks9.map (combine rows9) = basis := by decide +kernel
#print axioms spans9
def rows10 : List Nat := [8, 43, 6, 31, 4, 63]
def masks10 : List Nat := [63, 20, 16, 1, 50, 40]
theorem spans10 : masks10.map (combine rows10) = basis := by decide +kernel
#print axioms spans10
def rows11 : List Nat := [26, 18, 31, 48, 2, 9]
def masks11 : List Nat := [35, 16, 38, 3, 18, 26]
theorem spans11 : masks11.map (combine rows11) = basis := by decide +kernel
#print axioms spans11
def rows12 : List Nat := [26, 6, 40, 4, 51, 62]
def masks12 : List Nat := [21, 10, 8, 45, 38, 41]
theorem spans12 : masks12.map (combine rows12) = basis := by decide +kernel
#print axioms spans12
#check @spans0
#print spans0
end S3457.Cups
