"""Byte comparison of regenerated records with the deposited inputs."""

from batch import HERE, labels
from classes import D
from zipfile import ZipFile
from pathlib import Path

assert __debug__
for l in D:
    with ZipFile(HERE / f"models-{l}.zip") as z:
        names = [f"{l}-{m}.json" for i, m in labels() if i == l]
        assert sorted(z.namelist()) == sorted(names)
        for f in names:
            assert z.read(f) == (Path("data") / f).read_bytes(), f
with ZipFile(HERE / "trials.zip") as z:
    assert sorted(z.namelist()) == ["inputs.json", "real-input.json"]
    for f in z.namelist():
        assert z.read(f) == Path(f).read_bytes(), f
print("132 field records and both trial inputs reproduced byte for byte.")
