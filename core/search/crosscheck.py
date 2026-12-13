"""Cross-check the complete AS086 integer sieve with PARI's quartic routine."""
import csv
from charts import Q, quartic, Pari
from explicit import T

def main():
    with open('explicit-slopes.tsv') as f:
        ref={Q(row[0]):sorted(map(Q,row[1:])) for row in csv.reader(f,delimiter='\t')}
    actual=quartic(Pari(),tuple(Q(str(q)) for q in T),131072)
    if actual!=ref:raise ValueError('slope list mismatch')
    print('PARI and integer sieve agree',len(ref),'extenders and',sum(map(len,ref.values())),'valid slopes')

if __name__=='__main__':main()
