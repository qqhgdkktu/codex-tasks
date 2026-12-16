"""Verify the boundary identity over Z[U,r,C] using only Python's standard library.

Run: python3 -B boundary_identity.py DIRECTORY
Save https://people.maths.ox.ac.uk/flynn/genus2/kummer/duplication
as DIRECTORY/flynn.duplication. Only the first quartic is read as a polynomial.
"""

import ast
import hashlib
import re
import sys
from pathlib import Path

SHA256 = "4dde56dc9098fe0e3f7252f48f955411d198d8df551a422cf9427197bcaab8e8"

# Sparse polynomials. A sorted string represents a monomial, e.g. "CUUr"
# stands for C*U^2*r. The empty string is the constant monomial.
ONE = {"": 1}


def add(a, b, sign=1):
    out = a.copy()
    for m, n in b.items():
        out[m] = out.get(m, 0) + sign * n
    return {m: n for m, n in out.items() if n}


def mul(a, b):
    out = {}
    for i, u in a.items():
        for j, v in b.items():
            m = "".join(sorted(i + j))
            out[m] = out.get(m, 0) + u * v
    return {m: n for m, n in out.items() if n}


def polynomial(text, env):
    def expand(node):
        if isinstance(node, ast.Name):
            return env[node.id]
        if isinstance(node, ast.Constant) and type(node.value) is int:
            return {"": node.value} if node.value else {}
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return add({}, expand(node.operand), -1)
        if isinstance(node, ast.BinOp):
            a = expand(node.left)
            if isinstance(node.op, ast.Pow):
                n = ast.literal_eval(node.right)
                if type(n) is not int or not 0 <= n <= 8:
                    raise ValueError("Unexpected exponent")
                result = ONE
                for _ in range(n):
                    result = mul(result, a)
                return result
            b = expand(node.right)
            if isinstance(node.op, ast.Add):
                return add(a, b)
            if isinstance(node.op, ast.Sub):
                return add(a, b, -1)
            if isinstance(node.op, ast.Mult):
                return mul(a, b)
        raise ValueError(ast.dump(node))

    return expand(ast.parse(text, mode="eval").body)


def check(directory):
    raw = (directory / "flynn.duplication").read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError("Unexpected SHA-256 for flynn.duplication")
    match = re.search(r"^delta1\s*:=([^:;]+)[:;]", raw.decode("ascii"), re.MULTILINE)
    if not match:
        raise ValueError("First duplication polynomial missing")
    formula = "".join(match[1].split())
    env = {x: {x: 1} for x in "UrC"}

    # Multiply the linear factors in ascending coefficient order.
    f = [ONE]
    for root in "UUUUr":
        f = [add(a, mul(env[root], b), -1) for a, b in zip([{}] + f, f + [{}])]
    env.update({f"f{i}": v for i, v in enumerate(f + [{}])})
    env["R"] = polynomial("-f2-2*U*f3-4*U**2*f4-6*U**3", env)
    for i, entry in enumerate(("1", "2*U", "U**2", "R+C"), start=1):
        env[f"k{i}"] = polynomial(entry, env)
    if polynomial(formula, env) != {"CCC": 4}:
        raise ArithmeticError("Boundary identity failed")
    print("Z[U,r,C]: f(w)=(w-U)^4(w-r), delta1(1,2U,U^2,R+C)=4*C^3")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python3 -B boundary_identity.py DIRECTORY")
    check(Path(sys.argv[1]))
