"""Generate the required pairing row for one of the recorded twists.

Uses the preceding genus-two generator and its vendored pairing code.
Write the result to a fresh output file.
"""
import json
from pathlib import Path
import sys
from types import SimpleNamespace
from search import BASE, D
from fields import coordinates

sys.path.insert(0, str(BASE / "unbounded" / "genus2" / "generator"))
from rebuild import curve, descent, small, torsion, mat, certify


def generate(k,d):
    small.update(D.primes)
    original = curve.CurveModel.from_sextuple(D.cert["curve"]["sextuple"])
    C = curve.CurveModel.from_sextic(original.roots_e,
                                   lead=original.sextic_lead_raw*d)
    S = descent.compute_selmer(C, seed=1)
    assert S.complete
    B = {v.label: v.coords for v in S.basis}
    label = "eps_2" if d==60838489 else "required"
    if d==60838489:
        assert S.dim==8 and B[label]==coordinates(k)
    print(d,S.dim,flush=True)
    T = torsion.compute_torsion_data(C)
    L = mat.compute_left_class_pairing(C, T, S, label, coordinates(k), B,
                                       prec_bits_real=4096)
    print("twist", d, "support", len(L.support), "signs", L.global_products[0])
    result = SimpleNamespace(torsion=T, full_basis_labels=list(B),
                             full_basis_coords=list(B.values()))
    block = certify._serialize_left_data(L, result)
    basis = [{"label": label, "coords": list(map(str,coords)),
              "characters": block["target_characters"][label]}
             for label,coords in B.items()]
    witnesses = [{"place": row.place, "kind": v.kind, "w": str(v.w)}
                 for row in S.local_certificates for v in row.witnesses]
    return {"radicand":d, "mask":k,
            "curve":{"roots_e":list(map(str,C.roots_e)),
                     "leading":str(C.integral_sextic[-1]),
                     "y_scale":str(C.sextic_y_scale),
                     "quintic_roots":list(map(str,C.quintic_roots)),
                     "offset":str(C.quintic_offset), "scale":str(C.quintic_scale)},
            "selmer":{"support":list(S.support),"basis":basis,
                      "local_witnesses":witnesses},
            "block":block}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    target = Path(sys.argv[1])
    assert not target.exists()
    d = int(sys.argv[2]) if len(sys.argv)>2 else 60838489
    k = {60838489:52, 2008984849:52, 3309603529:52, 4523473849:107}[d]
    data = generate(k,d)
    with target.open("x") as f:
        json.dump(data, f, indent=1)
        f.write("\n")
