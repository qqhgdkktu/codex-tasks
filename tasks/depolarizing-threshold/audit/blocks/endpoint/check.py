"""Reproduce the finite checks in the note. Run with Python 3.12 without -O."""
import os,sys,time
from pathlib import Path
if not __debug__:raise RuntimeError('Assertions required')
os.environ.setdefault('VECLIB_MAXIMUM_THREADS','3')
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
os.environ.setdefault('OMP_NUM_THREADS','2')
from independent import local_paulis,physical,safeguards,equivariance
from gap import verify_gap
from tangent_rank import verify_tangent
from valid import readX,validate,test_basis,residual,nonext,primal,base,F
def main():
    start=time.time()
    if sys.argv[1:] not in ([],['--fast']):raise SystemExit('python check.py [--fast]')
    os.environ['C11_INTEGER']='0' if '--fast' in sys.argv else '1'
    print('Integer C++ dot products:',os.environ['C11_INTEGER'],flush=True)
    test_basis();local_paulis();verify_tangent()
    X=readX();residual(X)
    projections=validate(X)
    equivariance(projections)
    verify_gap(projections)
    print('FINITE CHECKS FOR THE ENDPOINT PASS',flush=True)
    # Independent regressions, separator for an earlier dual object and
    # a strictly feasible rational backup, not used to close the endpoint.
    physical();safeguards();nonext()
    assert primal(base/'tight2.json')==F('0.221392228')
    print('ALL CHECKS PASS',round(time.time()-start,1),'seconds',flush=True)
if __name__=='__main__':main()
