"""Check the signed solutions, published tables and audit transcripts.

Requires pypdf and fonttools for the Type 1 minus signs. This verifies consistency, not the exclusion proof.
"""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile
from json import loads
import re
from pypdf import PdfReader
from importlib.util import find_spec

if find_spec('fontTools') is None:
    raise SystemExit('Install fonttools to extract the signs from the Type 1 math font.')

if not __debug__:
    raise SystemExit("Assertions required.")
BASE = Path(__file__).resolve().parent
NAME = "konavle-exclusion"
BY = "Mikita Aharodni"
ROWS = [
    (561, Q(1,2), Q(33,4), Q(81,16)), (769, Q(2), Q(48), Q(20736)),
    (849, Q(1), Q(15), Q(432)), (4096, Q(1,5), Q(177,25), Q(4666248,390625)),
]


def compact(s):
    return "".join(s.split()).replace("−", "-")


def centre_checks():
    all_points = set()
    for label, u0, w0, z0 in ROWS:
        for i,j,k in product((-1,1), repeat=3):
            u,w,z = i*u0,j*w0,k*z0
            v = u*u
            assert w*w == 129*v*v+48*v+48
            coeff = [256,-2816,-1184,17200,47617,85798,37057,-8,2704]
            assert z*z == sum(t*v**m for m,t in enumerate(coeff))
            all_points.add((u,w,z))
    assert len(all_points) == 32
    print("Both square conditions checked on 32 distinct signed triples.")


def documents():
    en, ru = (BASE/(NAME+ending) for ending in (".pdf","-ru.pdf"))
    texts = []
    for path, pages, expected_links in [(en,11,22),(ru,7,10)]:
        book = PdfReader(str(path))
        assert len(book.pages) == pages and book.metadata.author == BY
        urls = set()
        text = []
        for i,p in enumerate(book.pages):
            assert abs(float(p.mediabox.width)-595.28)<1
            assert abs(float(p.mediabox.height)-841.89)<1
            t = p.extract_text()
            assert t.count(BY) == 1 and not any(s in t for s in ["??","�","[?]"])
            text.append(compact(t))
            for a in p.get("/Annots", []):
                url = a.get_object().get("/A",{}).get("/URI")
                if url:
                    assert url.startswith("https://")
                    urls.add(str(url))
        assert len(urls) == expected_links
        assert any("130/v2" in u for u in urls)
        assert any("open2.pdf" in u for u in urls)
        print(path.name, pages, "A4 pages and", len(urls), "external destinations.")
        texts.append("".join(text))
    with ZipFile(BASE/(NAME+"-ru.docx")) as ar:
        assert ar.testzip() is None
        doc = ET.fromstring(ar.read("word/document.xml"))
        assert ET.fromstring(ar.read("docProps/core.xml")).find("{*}creator").text == BY
        assert [len(doc.findall(".//{*}"+t)) for t in
                ("oMath","tbl","footnoteReference")] == [19,5,2]
        texts.append(compact("".join(doc.itertext())))
    for t in texts:
        for r in ROWS:
            assert "".join(map(str,r)) in t
        for num in ["162672472","55440","110880","645529","404773",
                    "264850","371293","104","4.36.0","10.10","2.17.4"]:
            assert num in t, num
    assert "15382497255320355943694182090214307928114690027315865226240" in texts[0]
    cert = loads((BASE/"certificate849.json").read_bytes())
    source = (BASE/(NAME+'.tex')).read_text()
    for i, pair in enumerate(zip(cert["c"],cert["d"],strict=True)):
        a,b = [str(321605712*Q(t)) for t in pair]
        assert f"{i}&${a}$&${b}$" in source and str(i)+a+b in texts[0]
    print("Central values, constants, 16 scalar coefficients, Word objects and notes checked.")


def transcripts():
    log = (BASE/"verification.txt").read_text()
    report = (BASE/"lean-audit.txt").read_text()
    main = (BASE.parent/"formal/axioms.txt").read_text()
    def names(s):
        return set(re.findall(r"^'([^']+)' (?:depends on axioms|does not depend on any axioms)",
                              s, flags=re.MULTILINE))
    assert report in log and len(names(report)) == 104
    assert len(names(report) | names(main)) == 172
    assert "Cover849.all_four" in names(report)
    assert log.count("\nREJECT ") == 35 and log.count("\n== ") == 32
    assert "PASS: alternate product -1." in log
    assert "PASS: 32 programs completed." in log
    assert "Traceback" not in log and "sorryAx" not in report
    print("32 runs, 35 damaged inputs, 104 declarations, 172 distinct across the combined reports.")


if __name__ == "__main__":
    centre_checks()
    documents()
    transcripts()
