"""One local point transferred to all seven charts of the shifted torsor."""

from marks import charts, apply, shiftdata, CHARTS, lp, direct
import json
from pairing import places, small
from precompute import dat
from functions import evaluate


def run(second=False):
    st = charts()
    shifts = {m: shiftdata(m) for l, m in CHARTS}
    data = {str(m): {} for l, m in CHARTS}
    norms = {str(m): {} for l, m in CHARTS}
    for p in [0] + small:
        apply(st, 32)
        pts = places(p, second)
        for l, m in CHARTS:
            apply(st, m)
            H0, eta = shifts[m]
            ns = [1] * 4
            rows = []
            for ll, r, Y, z in pts:
                if ll != l:
                    continue
                H, Z = lp.trans(Y, z, H0, eta)
                lp.test(H, Z, lp.alpha_at(l, r))
                pt = (l, r, H, Z)
                row = []
                for i in range(4):
                    g = (
                        direct.direct(pt, i, real=not p)
                        if second
                        else evaluate(pt, i, real=not p)
                    )
                    tag, b = dat(pt, g, p)
                    if not p:
                        ns[i] *= b
                    else:
                        ns[i] *= g if g.parent().degree() == 1 else g.norm()
                    row.append(b)
                rows.append([l, tag, row])
            if p:
                ns = [
                    [
                        int(x.valuation() % 2),
                        int(x.unit_part().residue(3 if p == 2 else 1)),
                    ]
                    for x in ns
                ]
            data[str(m)][str(p)] = rows
            norms[str(m)][str(p)] = ns
    old = json.load(open("local.json"))["norms"]
    for l, m in CHARTS:
        diff = []
        for p, row in norms[str(m)].items():
            for i, t in enumerate(row):
                oldt = old[p][4 * l + i]
                if (p == "0" and t != oldt) or (p != "0" and t[0] != oldt[0]):
                    diff.append((p, i))
        assert not diff
        print("norm parities agree", l, m, len(norms[str(m)]), "places")
    json.dump(
        dict(places=data, norms=norms),
        open("transport2.json" if second else "transport.json", "w"),
    )


if __name__ == "__main__":
    import sys

    run(len(sys.argv) > 1)
