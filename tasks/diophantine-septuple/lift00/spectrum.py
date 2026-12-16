from collections import Counter

from local import local, read, task


def spectrum():
    aux = read(task / "ideals3457/factors.json")[0]["aux"]
    branches = [
        row[1:]
        for row in read(task / "ideals3457/branches.json")
        if row[0] == 0 and row[1] in aux
    ]
    branches = list({tuple(br[:2]): br for br in reversed(branches)}.values())[::-1]
    print("aux p, base branches", len(aux), len(branches))
    assert {br[0] for br in branches} == set(aux)
    cc = Counter()
    for br in branches:
        p, _r, *_rs = br
        blocked, orders, gs = local(br)
        permitted = [
            s for s in range(16) if all(pow(row[s], (p - 1) // 2, p) == 1 for row in gs)
        ]
        cc["different parity"] += int(
            any((x - y) % 2 for x, y in zip(*orders.values()))
        )
        for e, v in orders.items():
            cc["forbidden", e] += sum(
                x % 2 for s, x in enumerate(v) if blocked[s] is not None
            )
            cc["zero", e] += sum(
                x % 2
                for s, x in enumerate(v)
                if blocked[s] is None and s not in permitted
            )
            for w in range(4):
                js = [w + t for t in (0, 4, 8, 12)]
                assert sum(v[j] for j in js) % 2 == 0 or set(js) & set(permitted)
        yield br, orders, permitted
    assert len(aux) == 129 and len(branches) == 159 and not cc["different parity"]
    for e in [1, -1]:
        assert cc["forbidden", e] == 916 and not cc["zero", e]
    print(cc)


if __name__ == "__main__":
    list(spectrum())
