"""Strict exclusion for proper subblocks near a padded three-qubit endpoint."""
from exact_outer import test,fmpq
if __name__=='__main__':
    a=10**14;z=9639629766787
    test(0,[0,3,5,6,56,59,61,62],[2*a,2*a,2*a,2*z,a,a,a,z],[0]*8,'.22139',1,margin=fmpq(4,10**6))
    # Bound inverse Lyapunov operator and F derivative along normalized rays.
    h=fmpq(2*22139,3*100000)
    assert 50000*2*h**6>1
    assert 224**2>50000
    assert (2*224+4*224**2+1)<202000
    assert 202000*fmpq(1,10**11)<fmpq(4,10**6)
    print('center and Lipschitz budgets PASS')
