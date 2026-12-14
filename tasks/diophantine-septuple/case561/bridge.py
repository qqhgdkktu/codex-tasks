"""Translate the prior Konavle reduction into the 561 quartic.

Read four JSON files from revision 14. Independently verify
the auxiliary representative and the translation of the residual class.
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
    basis = next(t for t in sol["records"] if t["mask"] == 561)["basis"]
    field = read("konavle_full2_field")
    corr = field["correction_generators"]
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
    assert [r for r in old["quartics"] if r["mask"] == 561] == [q]
F = GF(2)
bm = matrix(F, basis)
cm = matrix(F, [sum([ctx["2:"+str(i)]["global_columns"][j] for i in range(3)], [])
                for j in range(29)])


def word(k, n=38):
    return vector(F, ZZ(k).digits(2, padto=n))


def pack(w):
    return ZZ([int(x) for x in w], base=2)


gm = bm*cm
assert list(map(pack, bm)) == [796681,403375834,33819156,404816928,33751296,999424,34439168]
assert list(map(pack, gm)) == [
    64,198647716299,37651325322,149324732875,0,18254659584,768]
W = matrix(F, [word(k) for k in [64,1048576,18253611008,180388626432]]).row_space()
J, h = word(37648087041), word(3211264)
assert gm.rank() == 6 and set(map(pack, gm.left_kernel())) == {0,16}
assert W.dimension() == 4 and matrix(F, list(W.basis())+[J,h]).rank() == 6
gamma_words = {0,16,49,33}
preimage = sorted(gamma_words | {g ^ 32 for g in gamma_words})
for v, expected in zip([J*0,h,J,J+h], [preimage,[],[],[]], strict=True):
    vals = [k for k in range(128) if word(k,7)*gm-v in W]
    assert vals == expected
    print(pack(v), vals)
assert pack(word(49,7)*gm) == 18254659648
assert pack(word(32,7)*bm) == 3904<<8
assert q["correction_bits"] == [i for i in range(len(corr)) if 3904>>i & 1]
assert (q["mask"],q["word"],q["code"]) == (561,32,12)
c = PolynomialRing(QQ, "x")(list(map(QQ, q["X4"])))(beta)
assert prod(elt(corr[i]) for i in q["correction_bits"]) == c
assert (c/elt(chars[2]["d"])/elt(chars[3]["d"])).is_square()
print("PASS: word 32 -> selector 3904 -> c, code 12")

# The auxiliary curve uses the basis word 4. This is different from the
# word 32 being tested. The confirmation below is only a provenance check.
w = int(pack(word(4,7)*bm))
assert w == 33819156 and w % 256 == 20
F16 = NumberField(PolynomialRing(QQ, "T")(list(map(QQ, field["field_coefficients"]))), "l")


def lift(coeff):
    return F16(list(map(QQ, coeff)))


embed = K.hom([lift(field["K_generator_in_L"])], F16)
gamma = lift(field["gamma"])
assert gamma**2 == embed(3*(129*beta**2+48*beta+48))
d0 = prod(elt(a["d"]) for j,a in enumerate(field["solutions"]) if w>>j & 1)
z0 = prod(lift(a["z"]) for j,a in enumerate(field["solutions"]) if w>>j & 1)
z0 *= embed(prod(elt(a) for j,a in enumerate(corr) if w>>(8+j) & 1))
d,b0,b1 = [elt(ct["aux"][key]) for key in ("d","b0","b1")]
assert (d/d0).is_square()
assert ((embed(b0)+gamma*embed(b1))/z0).is_square()
print("PASS: auxiliary word 4 -> packed value 33819156, both square rescalings verified.")
