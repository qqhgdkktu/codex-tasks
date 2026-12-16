"""Direct projectors on all sampled places, with independent auxiliary signs.

Usage with Sage's Python:
    python3 -B audit_full.py TASK_ROOT SIGN_DIRECTORY [SLOT COUNT]
SLOT starts at zero. Run every slot and compare totals. If desired, supply one
integer index per further argument to restrict the computation for diagnosis.
"""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit_signs import *
from functools import lru_cache
import traceback


@lru_cache(maxsize=100000)
def cached(x):
    return mpq(x)


class Faster(Direct):
    """The same direct matrices, grouping factors with equal radical masks."""

    def val(self, v):
        h = cached(v)
        return self.K(
            int(h.numerator % self.p)
            * pow(int(h.denominator % self.p), -1, self.p)
            % self.p
        )

    def shape(self, roots, facts, sc):
        one = self.K.one()
        kap = [one] * 16
        BM = [[z] * 16 for z in sc]
        RR = mon(roots)
        a = [one] * 16
        b = a[:]
        for n, A, B in facts:
            Z = B * RR[n]
            a[n] *= A + Z
            b[n] *= A - Z
        for n in range(1, 16):
            assert a[n] and b[n]
            odd = n.bit_count() % 2
            c = (a[n], b[n])
            for s in range(16):
                f = c[(s & n).bit_count() % 2]
                if not odd:
                    kap[s] /= f
                for j in range(4):
                    if n >> j & 1:
                        BM[j][s] *= f
        return BM, kap


def verify(m, j, row, model, data):
    q = Faster(m, row, model, data)
    result = q.run(0)
    assert result == row[3]
    return result


def batch(slot, count, indices):
    start = time.monotonic()
    n = errors = 0
    assert 0 <= slot < count
    for m in MS:
        rows = read(INPUT / f"chi-{m}.json")
        data = [load(m, i) for i in range(4)]
        with ZipFile(ROOT / "sixteen3457/data/models.zip") as ar:
            model = json.loads(ar.read(f"{m}.json"))
        cached.cache_clear()
        for j in range(slot, len(rows), count):
            if indices and j not in indices:
                continue
            try:
                result = verify(m, j, rows[j], model, data)
            except Exception:
                print("ERROR", m, j, rows[j][:2], flush=True)
                traceback.print_exc()
                errors += 1
                continue
            n += 1
            print(
                "accepted",
                m,
                j,
                *rows[j][:2],
                *result,
                round(time.monotonic() - start, 1),
                flush=True,
            )
        print("mask", m, n, errors, round(time.monotonic() - start, 1), flush=True)
    print("summary", slot, count, n, errors, 64 * n, flush=True)
    assert not errors


if __name__ == "__main__":
    slot, count = map(int, sys.argv[3:5]) if len(sys.argv) > 3 else (0, 1)
    batch(slot, count, set(map(int, sys.argv[5:])))
