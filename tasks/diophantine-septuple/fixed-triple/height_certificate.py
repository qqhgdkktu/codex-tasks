"""Logarithmic height of a possible extension of S3457.

Run 'python3 ../torsion3457/replay.py 3' separately for the sieve proof.
This check uses the resulting congruence and the two height inequalities
in section 4 of unbounded/extensions.tex. It needs only Python 3.8+.
"""
from fractions import Fraction as Q
from hashlib import sha256
from math import gcd
from pathlib import Path


def modulus(path):
    data = path.read_bytes()
    assert sha256(data).hexdigest() == (
        "e973a73859359ee262f38c188fb8086f91f5b048efed8f72d6357332a801a41b"
    )
    header, *rows = data.splitlines()
    assert header == b"3 1511" and len(rows) == 1511
    M = 12
    for line in rows:
        q, n, *tests = map(int, line.split())
        assert q >= 2 and n >= 1 and len(tests) == 2 * n
        M *= q
    return M


def weighted_height_256P():
    # X(P) = 0 on Y^2 = X^3 + A X^2 + B X + C.
    A, B, C = 601, -4469256, 2857971600
    u, v = 0, 1
    for _ in range(8):
        F = u**4 - 2*B*u**2*v**2 - 8*C*u*v**3 + (B**2 - 4*A*C)*v**4
        G = 4*v*(u**3 + A*u**2*v + B*u*v**2 + C*v**3)
        assert G > 0
        g = gcd(F, G)
        u, v = F // g, G // g
    return max(abs(u), 2048*v)


def check(path):
    M = modulus(path)
    scale = 10**10446
    assert (M - 1)**2 > Q(3482, 1000)*scale

    # hhat_2(P) >= (log_2 H(256P) - (log_2 K)/3) / 256^2.
    K = 3687195139194178502656
    H = weighted_height_256P()
    assert H.bit_length() == 157313 and K < 2**72
    assert Q(157312 - 24, 256**2) > Q(12, 5)

    # Five positive terms in log 2 = 2 atanh(1/3).
    lower_log2 = sum(Q(2, j*3**j) for j in range(1, 10, 2))
    assert lower_log2 > Q(69314, 100000)

    # H(mP) <= 2048 max(|N|, d), 11 + (log_2 11)/3 < 13.
    # Since |m| >= M-1, h = log max(|N|, d) exceeds this lower bound.
    lower_h = (Q(12, 5)*(M - 1)**2 - 13)*lower_log2
    assert lower_h > Q(5792, 1000)*scale
    print("S3457: h > 5.792 * 10^10446 under the stated sieve and height bounds")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check(Path(__file__).resolve().parents[1] / "torsion3457" / "lift3.txt")
