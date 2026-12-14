from rebuild import *
from pathlib import Path
src=Path(sys.argv[1])
d=json.loads(src.read_text())
C=curve.CurveModel.from_sextuple(d['curve']['sextuple'])
Tor=torsion.compute_torsion_data(C)
S=descent.compute_selmer(C,seed=1)
assert len(S.basis)==7
eps=[[int(z)for z in b['coords']] for b in d['selmer']['basis'][5:]]
R=mat.compute_pairing_matrix(C,Tor,S,prec_bits_real=4096,override_residuals=[('eps_1',eps[1]),('eps_2',eps[0])])
assert R.quotient_matrix==[[1]*3]*3
print(certify.write_certificate(R,Path(sys.argv[2]),seed=1))
print('min margin',R.min_stability_bits)
