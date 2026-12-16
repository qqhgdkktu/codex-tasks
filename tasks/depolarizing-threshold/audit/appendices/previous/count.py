"""Independent coverage audit by enumeration of direct images. Input representatives in classes.C."""
from classes import C
from pathlib import Path
from itertools import permutations,combinations
from collections import Counter
import math
if not __debug__:raise SystemExit("Enable assertions")
def remap(w,bits):
    return sum(k for j,k in enumerate(bits) if w>>j&1)
def images(c):
    coords={tuple(sorted(remap(x,bits) for x in c)) for bits in permutations((1,2,4,8,16))}
    return {tuple(sorted(w^mask for w in shifted)) for shifted in coords for mask in range(32)}
def fixed(c):
    return any(len({s&bit for s in c})==1 for bit in (1,2,4,8,16))
if __name__=='__main__':
    certified={int(p.stem[1:]) for p in Path("sol").glob("c*.npz")}
    assert 79 not in certified
    assert len(C)==104
    allw=set(combinations(range(32),5))
    assert len(allw)==math.comb(32,5)==201376
    cts=Counter()
    for i,c in enumerate(C):
        orbit=images(c)
        assert not fixed(c) and orbit.issubset(allw)
        allw.difference_update(orbit)
        if i==79:
            assert orbit==images((1,2,4,8,16))
            kind="W5"
        elif i in certified:
            import numpy as np
            kind="lifted" if np.load("sol/c%i.npz"%i)['active'].size else "direct"
        else:kind="remaining"
        small_face=any(((x^y)|(x^z)|(x^w)).bit_count()<=3 for x,y,z,w in combinations(c,4))
        assert small_face==(kind=='remaining' or i in (36,37))
        cts[kind]+=len(orbit)
        print(i,kind,c,len(orbit))
    assert all(fixed(c) for c in allw)
    cts["fixed bit"]=len(allw)
    assert sum(cts.values())==201376
    print(len(certified), "integer proposals + W5",dict(cts))
    print("Covered via these families and fixed bit",sum(cts.values())-cts["remaining"])
