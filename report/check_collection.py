"""Check the distributed preprints, editable texts and standalone archives.

Python 3.10+ and pypdf. No network calls. These are publication checks,
not a test of the underlying mathematical statements.
"""
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from pypdf import PdfReader

ROOT = Path(__file__).resolve().parents[1]
GITHUB = "https://github.com/qqhgdkktu/diophantine-septuple/blob/main/"
CLASSIFICATION = GITHUB + "konavle/konavle-exclusion.pdf"
AUTHOR = "Mikita Aharodni"

# Filename, pages, Word counts (tables, native equations, reference notes).
PAPERS = {
    "report/diophantine-septuple-en": (18, None),
    "report/diophantine-septuple": (18, (10, 47, 14)),
    "report/prime-ratios": (3, None),
    "report/konavle": (9, None),
    "konavle/konavle-exclusion": (11, None),
    "konavle/konavle-exclusion-ru": (7, (5, 19, 2)),
    "case561/konavle-561": (5, None),
    "case561/konavle-561-ru": (5, (2, 26, 2)),
    "case769/konavle-769": (5, None),
    "case769/konavle-769-ru": (5, (2, 26, 2)),
    "case4096/konavle-4096": (6, None),
    "case4096/konavle-4096-ru": (6, (6, 24, 2)),
}


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def check_word(docx, counts, links):
    with ZipFile(docx) as z:
        require(z.testzip() is None, docx)
        body = ET.fromstring(z.read("word/document.xml"))
        core = ET.fromstring(z.read("docProps/core.xml"))
        require(core.findtext("{*}creator") == AUTHOR, docx)
        require(tuple(len(body.findall(".//{*}" + tag)) for tag in
                      ("tbl", "oMath", "footnoteReference")) == counts, docx)
        targets = {a.attrib["Target"] for name in z.namelist() if name.endswith(".rels")
                   for a in ET.fromstring(z.read(name)) if a.get("TargetMode") == "External"}
        require(targets == links, (docx, targets ^ links))


def check_pdf(name, pages, counts):
    path = ROOT / (name + ".pdf")
    book = PdfReader(path)
    require(len(book.pages) == pages and book.metadata.author == AUTHOR, name)
    links = set()
    for i, page in enumerate(book.pages, 1):
        require(abs(page.mediabox.width - 595.28) < 1 and
                abs(page.mediabox.height - 841.89) < 1, (name, i, "A4"))
        text = "".join(page.extract_text().split())
        require(AUTHOR.replace(" ", "") in text, (name, i, "author"))
        require(not any(t in text for t in ("??", "[?]", "\ufffd")), (name, i))
        if i == 1:
            require(any(t in text for t in ("14December2026", "14декабря2026")), name)
        for obj in page.get("/Annots", []):
            action = obj.get_object().get("/A")
            href = action.get_object().get("/URI") if action else None
            if href:
                require(href.startswith("https://"), href)
                if href.startswith(GITHUB):
                    target = href.removeprefix(GITHUB).split("#")[0]
                    require((ROOT / target).is_file(), (name, target))
                links.add(href)
    if name.startswith(("case", "report/")) and name != "report/prime-ratios":
        require(CLASSIFICATION in links, (name, "link to classification"))
    if counts:
        check_word(path.with_suffix(".docx"), counts, links)
    else:
        require(path.with_suffix(".tex").is_file(), name)
    print(f"{name}: {pages} pages, {len(links)} external destinations.")


def check_archive(n):
    directory = ROOT / f"case{n}"
    stem = f"konavle-{n}"
    with ZipFile(directory / (stem + ".zip")) as z:
        require(z.testzip() is None, stem)
        expected = {}
        for line in z.read(stem + "/SHA256SUMS").decode().splitlines():
            digest, name = line.split("  ")
            require(name not in expected, (stem, name))
            expected[name] = digest
        names = {stem + "/" + name for name in expected} | {stem + "/SHA256SUMS"}
        require(len(names) == len(z.namelist()) and set(z.namelist()) == names, stem)
        for name, digest in expected.items():
            data = z.read(stem + "/" + name)
            source = directory / name
            if name.startswith("prior/") or not source.is_file():
                matches = [p for d in ("formal", "families", "report", "case561", "case769")
                           if (p := ROOT / d / Path(name).name).is_file()]
                require(len(matches) == 1, name)
                source = matches[0]
            require(sha256(data).hexdigest() == digest and data == source.read_bytes(),
                    (stem, name, "stale or corrupt entry"))
        for suffix in (".pdf", ".tex", "-ru.pdf", "-ru.docx"):
            require(stem + suffix in expected, (stem, suffix))
        print(f"{stem}: {len(names)} archive entries checked.")


def main():
    for name, (pages, objects) in PAPERS.items():
        check_pdf(name, pages, objects)
    for n in (561, 769, 4096):
        check_archive(n)
    for folder in ("report", "konavle", "case561", "case769", "case4096"):
        base = ROOT if folder == "report" else ROOT / folder
        for line in (ROOT / folder / "SHA256SUMS").read_text().splitlines():
            expected, path = line.split("  ")
            require(sha256((base / path).read_bytes()).hexdigest() == expected, path)
    print("All five manifests agree with the distributed files.")


if __name__ == "__main__":
    main()
