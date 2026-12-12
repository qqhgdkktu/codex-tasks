"""Translate the prior Konavle reduction into the 4096 quartics.

Read four JSON files from revision 14. Independently verify
both auxiliary representatives and the three residual classes.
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
args = parser.parse_args()
assert sha256(args.archive.read_bytes()).hexdigest() == (
    "8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041")
with ZipFile(args.archive) as ar:
    def read(stem):
        return loads(ar.read(stem+".json"))
    ctx = read("konavle_all6_full2_local")["contexts"]
    sol = read("konavle_all6_full2_solve")
    basis = next(t for t in sol["records"] if t["mask"] == 4096)["basis"]
    field = read("konavle_full2_field")
    corr = field["correction_generators"]
    chars = read("data/konavle_selmer_pairing")["universal_basis"]
ct = loads(Path(__file__).with_name("certificate.json").read_bytes())
K = NumberField(PolynomialRing(QQ, "t")(list(map(QQ, ct["K"]))), "w")


def elt(coeff):
    return K(list(map(QQ, coeff)))


beta = elt(ct["beta"])
qs = [r["quartic"] for r in ct["targets"]]
assert [q["word"] for q in qs] == [80,32,112]
if args.quartics:
    old = loads(args.quartics.read_bytes())
    assert old["Psi"] == ct["Psi"]
    assert sorted(qs,key=lambda x:x["word"]) == [q for q in old["quartics"] if q["mask"] == 4096]
F = GF(2)
bm = matrix(F, basis)
cm = matrix(F, [sum([ctx["2:"+str(i)]["global_columns"][j] for i in range(3)], [])
                for j in range(29)])


def word(k, n=38):
    return vector(F, ZZ(k).digits(2, padto=n))


def pack(w):
    return ZZ([int(x) for x in w], base=2)


gm = bm*cm
assert list(map(pack, bm)) == [59377673,436743374,463471648,34210048,409600,33849344,589824]
assert list(map(pack, gm)) == [
    166429983488,17254464257,165429811659,148176372480,
    166431032064,148176371712,148176372480]
W = matrix(F, [word(k) for k in [39627,1048576,60934848512,148176371712]]).row_space()
J, h = word(2177217), word(18253611008)
assert gm.rank() == 6 and set(map(pack, gm.left_kernel())) == {0,72}
assert W.dimension() == 4 and matrix(F, list(W.basis())+[J,h]).rank() == 6
gamma_words = {0,49,72,121}
assert pack(word(49,7)*gm) == 148177420288
for v, reps in zip([J*0,h,J,J+h], [[0,32],[80,112],[],[]], strict=True):
    vals = [k for k in range(128) if word(k,7)*gm-v in W]
    expected = sorted({r ^ g for g in gamma_words for r in reps})
    assert vals == expected
    print("Coset",pack(v),vals,"representatives",reps)

coeffs = []
for q, selector, code in zip(qs,[3904,132224,134080],[12,16,28],strict=True):
    assert q["mask"] == 4096 and q["code"] == code
    assert pack(word(q["word"],7)*bm) == selector << 8
    assert q["correction_bits"] == [j for j in range(len(corr)) if selector>>j & 1]
    c = PolynomialRing(QQ, "x")(list(map(QQ,q["X4"])))(beta)
    assert prod(elt(corr[j]) for j in q["correction_bits"]) == c
    assert (c/prod(elt(a["d"]) for j,a in enumerate(chars) if code>>j & 1)).is_square()
    coeffs.append(c)
    print("PASS: word",q["word"],"selector",selector,"universal code",code)
assert coeffs[0]*coeffs[1] == coeffs[2]*elt(corr[10])**2
print("PASS: c80*c32 = c112*g10^2")

F16 = NumberField(PolynomialRing(QQ, "T")(list(map(QQ, field["field_coefficients"]))), "l")


def lift(coeff):
    return F16(list(map(QQ, coeff)))


embed = K.hom([lift(field["K_generator_in_L"])], F16)
gamma = lift(field["gamma"])
assert gamma**2 == embed(3*(129*beta**2+48*beta+48))
for row,word_id in zip(ct["curves"],[2,4],strict=True):
    w = int(pack(word(word_id,7)*bm))
    assert row["word"] == word_id and row["packed"] == w
    d0 = prod(elt(a["d"]) for j,a in enumerate(field["solutions"]) if w>>j & 1)
    z0 = prod(lift(a["z"]) for j,a in enumerate(field["solutions"]) if w>>j & 1)
    z0 *= embed(prod(elt(a) for j,a in enumerate(corr) if w>>(8+j) & 1))
    d,b0,b1 = [elt(row["aux"][key]) for key in ("d","b0","b1")]
    assert (d/d0).is_square()
    assert ((embed(b0)+gamma*embed(b1))/z0).is_square()
    print("PASS: auxiliary word",word_id,"packed value",w,"both square rescalings verified.")
