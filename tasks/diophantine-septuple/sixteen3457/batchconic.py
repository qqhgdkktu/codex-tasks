from conic import solve_quadratic
from sage.all import pari
import sys, json
from pathlib import Path
import traceback

if __name__ == "__main__":
    pari.allocatemem(256000000)
    root = Path("quadratic")
    root.mkdir(exist_ok=True)
    data = json.load(open("midnorm.json"))
    for s in map(int, sys.argv[1:]):
        for group in data["charts"]:
            l, m = group["l"], group["m"]
            for j in range(4):
                path = root / f"{m}-{j}-{s}.json"
                if path.exists():
                    continue
                try:
                    X, Y = solve_quadratic(l, m, j, s)
                    out = [[str(z[0]), str(z[1])] for z in [X, Y]]
                    path.write_text(json.dumps(out))
                    print("SOLUTION", l, m, j, s, path.stat().st_size, flush=True)
                except Exception:
                    print("ERROR", l, m, j, s, flush=True)
                    traceback.print_exc()
                    raise
