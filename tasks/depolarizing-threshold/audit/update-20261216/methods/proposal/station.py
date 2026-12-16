from contact import *
def directions(C,q):
    h=C.tup
    ys=[];ax=target(q)
    gf=ax[:,h].prod(axis=2)
    raw=gf[0]+gf[1]-2*gf[2]
    base=C.MT@(raw*C.weights)
    assert np.max(abs(base-C.target(q)))<1e-10
    for bit,sg in [(1,1.),(2,-1.)]:
        sw=swap(2,2+bit) if bit==1 else swap(3,4)
        left=((ax@B.reshape(42,-1)).reshape(3,32,32)@sw).reshape(3,-1)@B.reshape(42,-1).T
        left=tiny(left)
        assert np.allclose(left@B.reshape(42,-1),((ax@B.reshape(42,-1)).reshape(3,32,32)@sw).reshape(3,-1))
        z=[]
        for r in (1,2):
            A=np.zeros(len(h))
            for sub in it.combinations(range(5),r):
                val=0.
                for target_index,coef in enumerate((1,1,-2)):
                    for idx in (h,tr[h]):
                        val+=.5*coef*np.prod([(left if j in sub else ax)[target_index,idx[:,j]] for j in range(5)],axis=0)
                A+=val/math.comb(5,r)
            z.append(C.MT@(A*C.weights))
        if bit==1:ys=z
        else:ys=[x-y for x,y in zip(ys,z)]
    wr=[5-np.array([scalar[row[0]][row[j]] for row in labels],int)[h].sum(axis=1) for j in (1,2)]
    ws=[C.MT@(raw*C.weights*((wr[0]==j)*.5+(wr[1]==j)*.5)) for j in range(1,6)]
    assert np.linalg.norm(np.sum(ws,axis=0)-base)<1e-10
    return base,np.stack(ys+ws)
