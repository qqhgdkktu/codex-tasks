"""Generate rational shifts and chart transports for the seven fields."""

from pathlib import Path
import json
from sage.all import QQ, prod, pari
from rational import row, solve
from localpoints import W, ptadd, crt, fvalue, U, check, nrm
from models import basepoint
from shift import install
import localpoints as lp
import functions as fn
import direct

CHARTS = [(0, 47), (0, 50), (0, 38), (1, 34), (1, 37), (1, 43), (1, 42)]
DIR = Path("marks")


def shiftdata(m):
    theta = m ^ 32
    assert 1 <= theta < 32
    H, _ = basepoint()
    for j, w in enumerate(W[:4]):
        if theta >> j & 1:
            H = ptadd(H, QQ(w), QQ(0))
    if theta & 16:
        z = QQ(crt["curve"]["P0_W"])
        H = ptadd(H, z, fvalue(z).sqrt())
    check(H)
    assert H[0] ** 2 != 4 * H[1]
    eps = row(32)
    target = row(m)
    eta = []
    for j, w in enumerate(W):
        b = U(H, w) * eps[j] / target[j]
        assert b and b.is_square()
        eta.append(b.sqrt())
    den = nrm(H) * eps[-1] / target[-1]
    if prod(eta) != den:
        eta[-1] *= -1
    assert prod(eta) == den
    return H, eta


def generate():
    for l, m in CHARTS:
        H, eta = shiftdata(m)
        path = DIR / str(m)
        path.mkdir(parents=True, exist_ok=True)
        json.dump(
            dict(H=list(map(str, H)), eta=list(map(str, eta))),
            open(path / "bridge.json", "w"),
        )
        json.dump([solve(i, m) for i in range(4)], open(path / "rational.json", "w"))
        install(m, path, path / "rational.json")


def charts():
    states = {}
    for l, m in CHARTS + [(0, 32)]:
        path = DIR / str(m) if m != 32 else Path(".")
        install(m, path, path / "rational.json")
        states[m] = (lp.alpha[:], fn.fac.copy(), fn.DATA)
    return states


def apply(states, m):
    al, fac, data = states[m]
    lp.alpha[:] = al
    fn.fac.clear()
    fn.fac.update(fac)
    direct.DATA = data
    fn.DATA = data


if __name__ == "__main__":
    pari.allocatemem(128000000)
    generate()
