"""Checks on the distributed research note by Mikita Aharodni.

Run with Python 3.10+ and pypdf. No network or office software is needed.
These tests detect transcription and packaging errors, not omissions in a search.
"""
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from pypdf import PdfReader

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
AUTHOR = 'Mikita Aharodni'
NAME = 'diophantine-septuple'
MODULUS = '240351519614380561620221595159598561376792031676810394160'


def require(ok, label):
    if not ok:
        raise ValueError(label)


def word_checks():
    with ZipFile(HERE / (NAME + '.docx')) as word:
        require(word.testzip() is None, 'DOCX CRC')
        properties = ET.fromstring(word.read('docProps/core.xml'))
        require(properties.findtext('{*}creator') == AUTHOR, 'Word author')
        body = ET.fromstring(word.read('word/document.xml'))
        targets = {link.attrib['Target'] for name in word.namelist()
                   if name.endswith('.rels') for link in ET.fromstring(word.read(name))
                   if link.attrib.get('TargetMode') == 'External'}
    require(len(body.findall('.//{*}oMath')) == 27, 'native math blocks')
    require(len(body.findall('.//{*}footnoteReference')) == 14, 'reference notes')
    text = ''.join(body.itertext())
    require(AUTHOR in text and MODULUS in text, 'title page and final modulus')
    tables = [[[''.join(cell.itertext()).strip() for cell in row.findall('{*}tc')]
               for row in table.findall('{*}tr')] for table in body.findall('.//{*}tbl')]
    gibbs = list(map(Fraction, json.loads((ROOT / 'examples/gibbs.json').read_text())))
    table = next(t for t in tables if t[0][0] == 'i / j')
    passed = 0
    for i, x in enumerate(gibbs, 1):
        for j in range(i+1, 8):
            rad = 1 + x * gibbs[j-1]
            value = table[i][j-1]
            if (i, j) == (6, 7):
                require(value == 'нет корня' and rad == Fraction(1948081, 72900),
                        'Gibbs pair (6,7)')
                require(rad.numerator % 13 not in {a*a % 13 for a in range(13)},
                        'modular obstruction')
            else:
                r = Fraction(value)
                require(r >= 0 and r*r == rad, f'Gibbs pair ({i},{j})')
                passed += 1
    counts = next(t for t in tables if t[0][0] == 'Размер набора')
    data = (ROOT / 'height/census-5000.txt').read_text()
    expected = [[int(v) for v in m] for m in re.findall(
        r'^size ([2-7]) all (\d+) positive (\d+)$', data, re.M)]
    actual = [[int(''.join(v.split())) for v in row] for row in counts[1:]]
    require(len(expected) == 6 and actual == expected, 'signed and positive counts')
    print(f'Word: {passed} exact Gibbs roots, one failed pair, {len(expected)} census rows.')
    return targets


def pdf_checks(name):
    pdf = PdfReader(HERE / name)
    require(pdf.metadata.author == AUTHOR, f'{name} author')
    targets = set()
    contents = []
    for i, page in enumerate(pdf.pages, 1):
        for mm, pts in [(210, page.mediabox.width), (297, page.mediabox.height)]:
            require(abs(mm - float(pts)*25.4/72) < .1, f'{name} page {i} size')
        text = ''.join(page.extract_text().split())
        require(AUTHOR.replace(' ', '') in text, f'{name} page {i} byline')
        contents.append(text)
        for tag in page.get('/Annots', []):
            action = tag.get_object().get('/A')
            if action and action.get_object().get('/URI'):
                targets.add(str(action.get_object()['/URI']))
    require(MODULUS in ''.join(contents), f'{name} modulus')
    print(f'{name}: {len(contents)} A4 pages, {len(targets)} distinct external targets.')
    return targets


def main():
    word = word_checks()
    ru = pdf_checks(NAME + '.pdf')
    en = pdf_checks(NAME + '-en.pdf')
    require(ru == word and len(ru) == 16, 'Word and Russian PDF links')
    require(en == ru - {'https://arxiv.org/abs/1507.00569'}, 'English PDF bibliography')
    for line in (HERE / 'SHA256SUMS').read_text().splitlines():
        expected, file = line.split()
        require(hashlib.sha256((ROOT / file).read_bytes()).hexdigest() == expected, file)
    print('Manuscript checks passed.')


if __name__ == '__main__':
    main()
