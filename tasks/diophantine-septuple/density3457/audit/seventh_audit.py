"""Reconstruct the signed span in Sage and use PARI on the original cubics."""
import csv
from pathlib import Path
from sage.all import QQ, ZZ, pari, prod
if not __debug__:
    raise SystemExit("Assertions required")
root=Path(__file__).resolve().parents[2]
T=[QQ(0)]+list(map(QQ,(root/'unbounded/S3457.csv').read_text().split(',')[1].split()))
def run():
    pari.allocatemem(128000000,1000000000,silent=True)
    records=list(csv.DictReader((root/'density3457/seventh.csv').open()))
    assert len(records)==len(set(r['D'] for r in records))==128
    for m,r in enumerate(records):
        assert int(r['mask'])==m
        B=[QQ(-1)]+T[1:]
        D=QQ(prod(q for j,q in enumerate(B) if m>>j&1)).squarefree_part()
        assert D==ZZ(r['D'])
        assert len(set(r['I']))==len(r['I'])==3
        a,b,c=(D*T[int(i)] for i in r['I'])
        E=pari.ellinit([0,a+b+c,0,a*b+b*c+a*c,a*b*c])
        pari.setrand(29017+m)
        result=E.ellrank()
        print(m,r['I'],result[0],result[1],result[2],flush=True)
        assert result[0]==result[1]==0
    print('All 128 rank upper bounds are zero')
if __name__=='__main__':
    run()
