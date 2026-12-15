"""Audit the two stored sets of conic choices with the same base inputs."""
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile

here = Path(__file__).resolve().parent
data = here / "data"
if not __debug__:
    raise SystemExit("Enable assertions")


def read(f):
    return json.loads(f.read_text())


def main():
    hashes = read(data / "model-hashes.json")
    with ZipFile(data / "models.zip") as z:
        assert set(z.namelist()) == {m+".json" for m in hashes}
        for m, digest in hashes.items():
            assert sha256(z.read(m+".json")).hexdigest() == digest
    first = read(data / "conics.json")
    assert len(first) == 112 and len(hashes) == 7
    with tempfile.TemporaryDirectory() as name:
        tmp = Path(name).resolve()
        with ZipFile(data / "second-run.zip") as z:
            names = ["midnorm.json", "quartic.json", "sections.json"]
            names += ["quadratic/"+key+".json" for key in first]
            assert set(z.namelist()) == set(names)
            for item in names:
                dest = tmp / item
                assert tmp in dest.resolve().parents
                dest.parent.mkdir(exist_ok=True)
                dest.write_bytes(z.read(item))
        assert read(tmp/"midnorm.json") == read(data/"midnorm.json")
        equal = sum(read(tmp/"quadratic"/(key+".json")) == v for key,v in first.items())
        assert equal == 16 and read(tmp/"quartic.json") != read(data/"quartic.json")
        print("7 model digests match. The runs share 28 quadratic elements and 16 identical conic solutions.", flush=True)
        for folder in [here, tmp]:
            subprocess.run([sys.executable, "-B", str(here/"simpleconics.py"), str(here.parent)], cwd=folder, check=True)
            args = [] if folder == here else [str(here.parent), str(tmp), str(tmp/"sections.json")]
            subprocess.run([sys.executable, "-B", str(here/"sections.py"), *args], cwd=folder, check=True)


if __name__ == "__main__":
    main()
