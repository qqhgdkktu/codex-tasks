"""Optional regeneration of the primitive conic solutions via PARI."""
import json
from math import gcd
import sys
import cypari2
import check as C


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    W,S,basis = C.model()
    ledger = json.loads((C.BASE/"divisor3457"/"fields.json").read_text())
    pari = cypari2.Pari()
    pari.allocatemem(128*1024**2,1024*1024**2,silent=True)
    data = {}
    for k,d in ledger["survivors"]:
        triples = []
        delta = C.target(k,basis,S)
        for u in delta[:4]:
            answer = pari.qfsolve(pari.matdiagonal([1,-d,-u]))
            x,y,t = map(int,answer)
            assert gcd(x,y,t)==1 and t and x*x-d*y*y==u*t*t
            triples.append([x,y,t])
        C.case(W,S,k,d,delta,triples)
        data[str(d)] = [k,triples]
    stored = C.HERE/"norms.json"
    if stored.exists() and data!=json.loads(stored.read_text()):
        print("PARI returned different valid triples. All seven give contradictions.",file=sys.stderr)
    print(json.dumps(data,indent=2))


if __name__=="__main__":
    main()
