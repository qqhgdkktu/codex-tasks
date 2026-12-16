"""Local tensor implementation for proposals. The interval checker uses a different construction."""
import numpy as np,sys,time
T=1-4*.22139222/3
def phi(A,t=T):
    D=A.shape[-1]
    A=A.copy(order='C')
    for s in range(D.bit_length()-1):
        k=1<<s;b=D//(2*k)
        M=A.reshape(-1,b,2,k,b,2,k)
        tr=(M[:,:,0,:,:,0,:]+M[:,:,1,:,:,1,:])*((1-t)*.5)
        A*=t
        M[:,:,0,:,:,0,:]+=tr
        M[:,:,1,:,:,1,:]+=tr
    return A
