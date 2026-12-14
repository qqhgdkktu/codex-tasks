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
OLD_MODULUS = '240351519614380561620221595159598561376792031676810394160'


MODULUS = str(64 * int(OLD_MODULUS))
REVISION = [OLD_MODULUS, MODULUS, '7489', '2561', '2440', '2488',
            '53756362752', '37650276810', '166431032064', '148176371712',
            '148176372480', '245685551104', '4096', 'signs_agree']


def revision_checks(text, name):
    s = ''.join(text.split())
    for item in REVISION:
        require(item in s, f'{name} revision item {item}')
    require('??' not in s, f'{name} unresolved reference')
    require('97statements' in s or '97вспомогательныхутверждений' in s,
            f'{name} formal scope')
    require('14December2026' in s or '14декабря2026' in s, f'{name} edition date')
    require('SageMath10.10' in s and 'KonavleCovers' in s, f'{name} supplement')
    require('1010115' in s or '10¹¹⁵' in s, f'{name} height exponent')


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
    require(len(body.findall('.//{*}oMath')) == 47, 'native math blocks')
    require(len(body.findall('.//{*}footnoteReference')) == 14, 'reference notes')
    text = ''.join(body.itertext())
    require(AUTHOR in text and MODULUS in text, 'title page and final modulus')
    revision_checks(text, 'Word')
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
    text = ''.join(contents)
    require('??' not in text, f'{name} unresolved reference')
    require('14December2026' in text or '14декабря2026' in text, f'{name} revision')
    if name == 'konavle.pdf':
        require(len(contents) == 9, 'Konavle supplement length')
        for token in [MODULUS, '97Lean', 'SageMath10.10', '2048', '3904', '134528',
                      '132224', '134080', '4392571', '10122199', '4718369',
                      '19625959', '99421097', '103805599']:
            require(token in text, f'{name} missing {token}')
    elif name == 'prime-ratios.pdf':
        require(len(contents) == 3, 'short note length')
        require('Green' in text and 'Tao' in text, 'prime note references')
        require('https://doi.org/10.4007/annals.2010.171.1753' in targets, 'prime note DOI')
    else:
        require(len(contents) == 18, f'{name} main paper length')
        require(MODULUS in text, f'{name} modulus')
        revision_checks(text, name)
    print(f'{name}: {len(contents)} A4 pages, {len(targets)} distinct external targets.')
    return targets


def main():
    word = word_checks()
    ru = pdf_checks(NAME + '.pdf')
    en = pdf_checks(NAME + '-en.pdf')
    pdf_checks('konavle.pdf')
    pdf_checks('prime-ratios.pdf')
    require(ru == word and len(ru) == 28, 'Word and Russian PDF links')
    require(en == ru - {'https://arxiv.org/abs/1507.00569'}, 'English PDF bibliography')
    for file in ('report/konavle.pdf', 'konavle/konavle-exclusion.pdf'):
        require('https://github.com/qqhgdkktu/diophantine-septuple/blob/main/' + file in en,
                'current companion link ' + file)
    for line in (HERE / 'SHA256SUMS').read_text().splitlines():
        expected, file = line.split()
        require(hashlib.sha256((ROOT / file).read_bytes()).hexdigest() == expected, file)
    print('Manuscript checks passed.')


if __name__ == '__main__':
    main()
