"""Flynn genus-2 Kummer formulas. Original data at
https://people.maths.ox.ac.uk/flynn/genus2/kummer/
No direct execution of external code. API uses zero-based indices.
"""

import ast
import hashlib
import re
import sys
from pathlib import Path

D = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent


def read(name, sha):
    raw = (D / ("flynn." + name)).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == sha
    return "".join(
        "".join(l.split()) for l in raw.decode().splitlines() if not l.startswith("#")
    ).replace("^", "**")


from kummer import B, delta, f


def parse(expr, nvar, f):
    one = (0,) * nvar

    def add(a, b, m=1):
        a = a.copy()
        for k, v in b.items():
            a[k] = a.get(k, 0) + m * v
        return {k: v for k, v in a.items() if v}

    def mul(a, b):
        z = {}
        for i, u in a.items():
            for j, v in b.items():
                k = tuple(aa + bb for aa, bb in zip(i, j))
                z[k] = z.get(k, 0) + u * v
        return {k: v for k, v in z.items() if v}

    def convert(node):
        if isinstance(node, ast.Constant) and type(node.value) == int:
            return {one: node.value}
        if isinstance(node, ast.Name):
            assert re.fullmatch("[kl][1-4]|f[0-6]", node.id)
            letter, index = node.id
            if letter == "f":
                return {one: f[int(index)]}
            i = int(index) - 1 + 4 * (letter == "l")
            assert i < nvar
            return {tuple(int(i == j) for j in range(nvar)): 1}
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return add({}, convert(node.operand), -1)
        if isinstance(node, ast.BinOp):
            left = convert(node.left)
            if isinstance(node.op, ast.Pow):
                assert (
                    isinstance(node.right, ast.Constant) and 0 <= node.right.value <= 8
                )
                a = {one: 1}
                for _ in range(node.right.value):
                    a = mul(a, left)
                return a
            right = convert(node.right)
            if isinstance(node.op, ast.Mult):
                return mul(left, right)
            if isinstance(node.op, ast.Add):
                return add(left, right)
            if isinstance(node.op, ast.Sub):
                return add(left, right, -1)
        raise ValueError(ast.dump(node))

    z = convert(ast.parse(expr, mode="eval").body)
    assert all(sum(k) == 4 and (nvar == 4 or sum(k[:4]) == 2) for k in z)
    return z


def forms(f):
    b = read(
        "biquadratic.forms",
        "1dec887c5a72fbc91da45349b7b0e6d84d619ec517ca7e7e1b8b910db585b94c",
    )
    d = read(
        "duplication",
        "4dde56dc9098fe0e3f7252f48f955411d198d8df551a422cf9427197bcaab8e8",
    )
    B = {
        (int(i) - 1, int(j) - 1): parse(expr, 8, f)
        for i, j, expr in re.findall(r"BBB\[(\d),(\d)\]:=([^:;]+)[:;]", b)
    }
    delta = {
        int(i) - 1: parse(expr, 4, f)
        for i, expr in re.findall(r"delta(\d):=([^:;]+)[:;]", d)
    }
    assert len(B) == 16 and len(delta) == 4
    assert all(B[i, j] == B[j, i] for i, j in B)
    assert all(P == {k[4:] + k[:4]: v for k, v in P.items()} for P in B.values())
    return B, delta


if __name__ == "__main__":
    assert forms(f) == (B, delta)
    print("All specializations match the two SHA-256 verified Flynn formula files.")
