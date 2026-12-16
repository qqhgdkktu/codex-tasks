import numpy as np, math, itertools as it
from functools import lru_cache
from flint import fmpz_mat as Z
def genorbits():
    d={}
    for i,j in it.product(range(8),repeat=2):
        if (i^j).bit_count()%2:
            d.setdefault((i.bit_count(),j.bit_count(),(i&j).bit_count()),np.zeros((8,8),int))[i,j]=1
    return np.stack(list(d.values()))
orbits=genorbits()
A=np.array([0,1,1,0,1,0,0,0])
Z1=np.array([0,0,0,0,0,0,0,1])
