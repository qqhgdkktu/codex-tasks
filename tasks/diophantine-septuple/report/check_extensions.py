"""Verify the eight extension papers and their data, using Python and pypdf.

These are publication checks. Replay the proof computations separately as
specified by the README of each paper. Run with assertions enabled.
"""
from collections import Counter
import csv
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import isqrt
from pathlib import Path, PurePosixPath
import re
from urllib.parse import unquote, urlsplit
from zipfile import ZipFile

from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]
PAPERS = {
    "general": ("antipodal", 16),
    "irregular": ("four-cycles", 13),
    "theta": ("regular-quintuples", 16),
    "heptagon": ("heptagon", 13),
    "core": ("core", 14),
    "last-pair": ("last-pair", 8),
    "unbounded": ("extensions", 16),
    "rank3457": ("descent", 8),
}
AUTHOR = "Mikita Aharodni"


def manifest(data, read):
    names = set()
    for line in data.decode().splitlines():
        digest, name = line.split("  ", 1)
        path = PurePosixPath(name)
        assert not path.is_absolute() and ".." not in path.parts, name
        assert name not in names and sha256(read(name)).hexdigest() == digest, name
        names.add(name)
    return names


def check_paper(folder, stem, pages):
    directory = ROOT / folder
    read = lambda name: (directory / name).read_bytes()
    files = manifest(read("SHA256SUMS"), read)
    pdf, tex = stem + ".pdf", stem + ".tex"
    assert {pdf, tex, "RESULT-RU.md", "README.md"} <= files
    reader = PdfReader(directory / pdf)
    assert reader.metadata.author == AUTHOR and len(reader.pages) == pages
    assert AUTHOR in read(tex).decode() and AUTHOR in read("RESULT-RU.md").decode()
    for number, page in enumerate(reader.pages, 1):
        assert abs(float(page.mediabox.width) - 595.28) < 1
        assert abs(float(page.mediabox.height) - 841.89) < 1
        text = page.extract_text()
        assert AUTHOR in text and "??" not in text and "[?]" not in text, (pdf, number)
    suffix = ".zip" if folder == "unbounded" else "-reproduction.zip"
    with ZipFile(directory / (stem + suffix)) as archive:
        assert archive.testzip() is None
        members = manifest(archive.read("SHA256SUMS"), archive.read)
        assert len(members) + 1 == len(archive.namelist())
        assert members | {"SHA256SUMS"} == set(archive.namelist())
        prefix = "" if folder == "unbounded" else folder + "/"
        assert archive.read(prefix + tex) == read(tex)
        assert archive.read((prefix if folder == "rank3457" else "") + pdf) == read(pdf)
        if folder in {"rank3457", "unbounded"}:
            root = ROOT if folder == "rank3457" else directory
            for name in members:
                assert archive.read(name) == (root / name).read_bytes(), name
        else:
            for name in members:
                if name.startswith(prefix) and name != prefix + "README.md":
                    assert archive.read(name) == (ROOT / name).read_bytes(), name
    print(f"{pdf}: {pages} pages, {len(files)} files and {len(members)} archive entries verified.")


def check_table():
    with (ROOT / "unbounded/results.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == len({row["id"] for row in rows}) == 67
    assert Counter(row["extension"] for row in rows) == {"excluded": 66, "open": 1}
    unique = set()
    for row in rows:
        a = [Fraction(row[f"a{i}"]) for i in range(1, 7)]
        assert len(set(a)) == 6 and all(a)
        unique.add(min(tuple(sorted(a)), tuple(sorted(-x for x in a))))
        for x, y in combinations(a, 2):
            z = 1 + x * y
            assert z >= 0 and isqrt(z.numerator) ** 2 == z.numerator
            assert isqrt(z.denominator) ** 2 == z.denominator
        if row["extension"] == "open":
            assert (row["id"], row["rank_lower"], row["rank_upper"]) == ("S3457", "1", "3")
            with (ROOT / "unbounded/S3457.csv").open(newline="") as stream:
                assert a == list(map(Fraction, next(csv.reader(stream))[1].split()))
    assert len(unique) == 67
    with (ROOT / "rank3457/twists.csv").open(newline="") as stream:
        twists = list(csv.DictReader(stream))
    assert len(twists) == len({row["d"] for row in twists}) == 26
    assert Counter(row["rank_upper"] for row in twists) == {"1": 7, "2": 11, "3": 8}
    assert all(row["rank_lower"] == "1" and row["mask"] == row["norm_kernel_mask"]
               for row in twists)
    lean = (ROOT / "rank3457/logs/lean.log").read_text()
    assert lean.count("depends on axioms: [propext]") == 4
    assert lean.count("does not depend on any axioms") == 1 and "sorryAx" not in lean
    print("67 sextuples up to sign, 1,005 pair tests, 26 twist rows and five Lean reports checked.")


def check_links():
    documents = [ROOT / "README.md", ROOT / "report/README.md"]
    for folder in PAPERS:
        documents.extend((ROOT / folder).rglob("*.md"))
    count = 0
    for doc in documents:
        text = doc.read_text()
        for number, line in enumerate(text.splitlines(), 1):
            links = re.findall(r"\[([^\]]+)\]\(([^ )]+)\)", line)
            assert len(links) == len(set(links)), (doc, number, "duplicate link")
        for href in re.findall(r"\]\(([^ )\n]+)", text):
            url = urlsplit(href)
            if not url.scheme and url.path:
                path = (doc.parent / unquote(url.path)).resolve()
                assert path.is_relative_to(ROOT) and path.exists(), (doc, href)
                count += 1
    print(f"{count} local Markdown links resolved. External URLs and fragments are not tested.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python without -O.")
    for folder, (stem, pages) in PAPERS.items():
        check_paper(folder, stem, pages)
    check_table()
    check_links()
