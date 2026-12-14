"""Rebuild the pairing for the five-factor curve of S4133."""
from rebuild import ROOT, curve, descent, mat, torsion, certify
from pathlib import Path
from fractions import Fraction as Q
import csv
import sys

if __name__ == '__main__':
    if len(sys.argv)!=2 or not __debug__:
        raise SystemExit('usage: rebuild_antipodal.py NEW_FOLDER')
    T = tuple(map(Q,next(csv.reader((ROOT.parents[1]/'S4133.csv').open()))[1].split()))
    # x=e/(1+e). These parameters need not form a Diophantine sextuple.
    C = curve.CurveModel.from_sextuple([v+1 for v in T[1:]]+[Q(1)])
    directory = Path(sys.argv[1])
    directory.mkdir(parents=True,exist_ok=False)
    tor = torsion.compute_torsion_data(C)
    sel = descent.compute_selmer(C,seed=1)
    assert tor.torsion_order == 16 and sel.dim == 7
    result = mat.compute_pairing_matrix(C,tor,sel,prec_bits_real=2048)
    assert result.rank_upper == 1 and result.quotient_matrix[0][1] == -1
    print(certify.write_certificate(result,directory/'exception-0.json',seed=1))
