"""Six deliberate corruptions of copies of the norm data."""

from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
import json
import check32

if not __debug__:
    raise RuntimeError("Enable assertions")
here = Path(__file__).resolve().parent
data = here / "data"


def main(tmp):
    stage = tmp / "stage.json"
    rows = check32.read(data / "sixteen.json")
    z0 = check32.read(data / "multipliers.json")

    def trial(name, err, rec, mm=z0, fold=None):
        stage.write_text(json.dumps(rec))
        alt = tmp / "mult.json"
        alt.write_text(json.dumps(mm))
        try:
            with redirect_stdout(StringIO()):
                check32.audit(here.parent, data / "octic.json", alt, stage, fold)
        except AssertionError as exc:
            if str(exc) != err:
                raise
            print(name, "rejected", exc)
        else:
            raise ArithmeticError("Mutation accepted: " + name)

    rec = deepcopy(rows)
    del rec["47-0-2"]
    trial("missing lift", "sixteen keys", rec)
    for label, idx, t in [("X", 0, "47-0-2"), ("W", 1, "47-0-3")]:
        rec = deepcopy(rows)
        rec[t][idx][idx][idx][idx] = str(idx)
        trial("modified " + label, str((t, "den")), rec)
    z = deepcopy(z0)
    z["47-0-1"][0][0] = "0"
    trial("modified z", str(("47-0-2", "den")), rows, z)
    out = tmp / "expanded"
    out.mkdir()
    with ZipFile(data / "expanded.zip") as ar:
        for _, m in check32.CHARTS:
            for j in range(4):
                name = f"{m}-{j}.json"
                (out / name).write_bytes(ar.read(name))
    item = out / "47-0.json"
    ref = check32.read(item)
    for key, k, j in [("lift", 7, 1), ("square", 1, 0)]:
        row = deepcopy(ref)
        row[key][k][j] = "0"
        item.write_text(json.dumps(row))
        trial("modified " + key, str(("expanded", k)), rows, z0, out)


if __name__ == "__main__":
    with TemporaryDirectory() as name:
        main(Path(name))
