"""Translate the prior Konavle reduction into the 769 quartic.

Read four JSON files from revision 14. With --higher, additionally
check the change of coefficients from the published cover 689 data.
This checks finite linear algebra and representatives. It makes no claim
about completeness of the descent or the Mordell-Weil sieve.
"""
from argparse import ArgumentParser
from hashlib import sha256
from json import loads
from pathlib import Path
from zipfile import ZipFile
from sage.all import GF, QQ, ZZ, NumberField, PolynomialRing, matrix, prod, vector

if not __debug__:
    raise SystemExit("Run with assertions enabled.")
parser = ArgumentParser(description=__doc__)
parser.add_argument("archive", type=Path, help="dyadic.zip, revision 14")
parser.add_argument("--quartics", type=Path)
parser.add_argument("--higher", type=Path, help="Higher-descent attachment, revision 4")
args = parser.parse_args()
assert sha256(args.archive.read_bytes()).hexdigest() == (
    "8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041")
with ZipFile(args.archive) as ar:
    def read(stem):
        return loads(ar.read(stem+".json"))
    ctx = read("konavle_all6_full2_local")["contexts"]
    sol = read("konavle_all6_full2_solve")
    basis = next(t for t in sol["records"] if t["mask"] == 769)["basis"]
    corr = read("konavle_full2_field")["correction_generators"]
    chars = read("data/konavle_selmer_pairing")["universal_basis"]
ct = loads(Path(__file__).with_name("certificate.json").read_bytes())
K = NumberField(PolynomialRing(QQ, "t")(list(map(QQ, ct["K"]))), "w")


def elt(coeff):
    return K(list(map(QQ, coeff)))


beta = elt(ct["beta"])
q = ct["quartic"]
if args.quartics:
    old = loads(args.quartics.read_bytes())
    assert old["Psi"] == ct["Psi"]
    assert [r for r in old["quartics"] if r["mask"] == 769] == [q]
F = GF(2)
bm = matrix(F, basis)
cm = matrix(F, [sum([ctx["2:"+str(i)]["global_columns"][j] for i in range(3)], [])
                for j in range(29)])


def word(k, n=38):
    return vector(F, ZZ(k).digits(2, padto=n))


def pack(w):
    return ZZ([int(x) for x in w], base=2)


gm = bm*cm
assert list(map(pack, bm)) == [70397569,68420722,70387336,34210048,409600,33849344,589824]
assert list(map(pack, gm)) == [
    230589294400,245686626048,214482117632,148176372480,
    166431032064,148176371712,148176372480]
W = matrix(F, [word(k) for k in [832,14680064,99589554176,245685551104]]).row_space()
J, h = word(118997744760), word(53757443128)
assert gm.rank() == 6 and set(map(pack, gm.left_kernel())) == {0, 72}
assert W.dimension() == 4 and matrix(F, list(W.basis())+[J,h]).rank() == 6
for v, expected in zip([J*0,h,J,J+h], [[0,29,72,85],[],[],[40,53,96,125]], strict=True):
    vals = [k for k in range(128) if word(k,7)*gm-v in W]
    assert vals == expected
    print(pack(v), vals)
assert pack(word(85,7)*gm) == 832
assert vals == sorted([96,96^72,96^85,96^72^85])
assert pack(word(96,7)*bm) == 134528<<8
assert q["correction_bits"] == [i for i in range(len(corr)) if 134528>>i & 1]
assert 3 == elt(chars[0]["d"])
c = PolynomialRing(QQ, "x")(list(map(QQ, q["X4"])))(beta)
assert prod(elt(corr[i]) for i in q["correction_bits"]) == c
assert (c/elt(chars[3]["d"])/elt(chars[4]["d"])).is_square()
print("PASS: word 96 -> selector 134528 -> c, code 24")

if args.higher:
    assert sha256(args.higher.read_bytes()).hexdigest() == (
        "563b06865a7540143dd72b43f2ec69200224ff922a5cd720dac7b50b05caf8d0")
    with ZipFile(args.higher) as ar:
        initial = loads(ar.read("theta2_689_class1/konavle_next_pairing_reduce.json"))
        reduced = initial["reduced"]
        model = loads(ar.read("data/konavle_twist_basis.json"))
    assert elt(model["beta_coefficients"]) == beta
    assert list(map(QQ, model["field_coefficients"])) == list(map(QQ, ct["K"]))
    ratio = (4-beta)/elt(reduced["delta"])
    for key in ("d", "h", "b0", "b1"):
        factor = K.one() if key == "d" else ratio
        assert elt(ct["aux"][key]) == factor*elt(reduced[key])
    print("PASS: verified the auxiliary coefficients from the revision 4 model.")
