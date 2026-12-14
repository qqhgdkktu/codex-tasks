from pathlib import Path
import json
from fractions import Fraction as Q
rows=json.loads(Path('genus2/jets.json').read_text())
s="""import Std
/- Mikita Aharodni, 13 December 2026.
   The residue computation at each chosen prime. No assertion about rank. -/
namespace Disks
set_option maxHeartbeats 6000000
set_option maxRecDepth 9000

def check (p : Nat) (xs : List (Int × Int)) : Bool :=
  let sq := (List.range p).foldl (fun m u => m ||| (1 <<< ((u*u)%p))) (0:Nat)
  let c := xs.map fun (a,b) => (((a*b) % (p:Int)).toNat, ((b*b) % (p:Int)).toNat)
  c.all (fun (_,b) => b != 0) &&
  c.any (fun (t,_) => t != 0 && sq.testBit t) &&
  c.any (fun (t,_) => !(sq.testBit t)) &&
  (List.range p).all (fun u => u == 0 || c.any fun (t,v) => !(sq.testBit ((v+t*u)%p)))

"""
for r in sorted(rows,key=lambda y:y['id']):
    coords=",".join("(%s,%s)"%(q.numerator,q.denominator)for q in map(Q,r['T']))
    s+="theorem %s : check %d [%s] = true := by decide +kernel\n"%(r['id'],r['p'],coords)
s+='end Disks\n'
for r in sorted(rows,key=lambda y:y['id']):s+="#check Disks.%s\n#print axioms Disks.%s\n"%(r['id'],r['id'])
Path('formal/Disks.lean').write_text(s)
