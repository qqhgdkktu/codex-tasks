"""Complete representatives up to permutations/bit flips of five positions."""
from classify import *
C=list(classes(5))
F=set(orbit([0,1,2,28]))|set(orbit([0,1,2,29]))|set(orbit([0,1,2,31]))
G=set(orbit([0,3,5,6]))
def pattern(c):return [i for i in range(len(c)) if canon(c[:i]+c[i+1:]) in F]
def critical(c):return [i for i in range(len(c)) if canon(c[:i]+c[i+1:]) in G]
if __name__=='__main__':
    print("nclasses",len(C))
    for k,c in enumerate(C):
        if pattern(c) or critical(c):print(k,c,pattern(c),critical(c))
