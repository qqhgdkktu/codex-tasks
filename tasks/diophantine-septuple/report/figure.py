"""Draw the exact compatibility graph for the example of Gibbs.

Run from any directory. The SVGs are stand-alone and have an accessible
description. Each edge has a title with its rational square root or radicand.
"""
import json
from fractions import Fraction
from pathlib import Path
import sys
from xml.sax.saxutils import escape

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from check import audit, parse

values = parse(json.loads((HERE.parent / 'examples/gibbs.json').read_text()))
rows = list(audit(values))
bad = [(i, j, q) for i, j, q, r in rows if r is None]
assert len(rows) == 21 and bad == [(6, 7, Fraction(1948081, 72900))]
q = bad[0][2]
residues = sorted({i * i % 13 for i in range(13)})
assert q.numerator % 13 == 5 and 5 not in residues

points = [(93, 316), (145, 145), (319, 81), (493, 145),
          (545, 316), (423, 482), (215, 482)]
navy, blue, red = '#142f43', '#276884', '#a53826'


def render(lang):
    ru = lang == 'ru'
    heading = 'Пример Гиббса' if ru else 'The Gibbs example'
    passed = '20 пар дают квадрат' if ru else '20 pairs give a square'
    failed = 'Пара (6, 7) не даёт квадрата' if ru else 'Pair (6, 7) fails'
    desc = ('Любые два из семи чисел, кроме шестого и седьмого, дают квадрат '
            'после умножения и прибавления единицы.' if ru else
            'The product plus one is a rational square for all pairs '
            'except the sixth and seventh entries.')
    squares = 'Квадраты по модулю 13' if ru else 'Squares modulo 13'
    content = ['<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="600" '
               'viewBox="0 0 1200 600" role="img" aria-labelledby="name description">',
               f'<title id="name">{heading}</title><desc id="description">{desc}</desc>',
               '<rect width="1200" height="600" fill="white"/>']
    add = content.append

    def label(x, y, value, size=24, color=navy, anchor='start', serif=False):
        family = 'Georgia, Times New Roman, serif' if serif else 'Arial, sans-serif'
        add(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="{family}" '
            f'fill="{color}" font-size="{size}">{escape(str(value))}</text>')

    def line(x, y, a, b, good=True, title=''):
        style = (f'stroke="{blue}" stroke-width="2.4" opacity="0.82"' if good else
                 f'stroke="{red}" stroke-width="4" stroke-dasharray="10 7"')
        add(f'<line x1="{x}" y1="{y}" x2="{a}" y2="{b}" {style}>'
            f'<title>{escape(title)}</title></line>')

    for i, j, rad, root in rows:
        tip = f'1 + ({values[i-1]}) × ({values[j-1]}) = '
        tip += f'({root})²' if root is not None else str(rad)
        line(*points[i-1], *points[j-1], root is not None, tip)
    locations = [(73,403), (140,100), (319,36), (498,100),
                 (564,403), (423,546), (215,546)]
    for k, ((x, y), (a, b), value) in enumerate(zip(points, locations, values), 1):
        col = red if k > 5 else navy
        add(f'<circle cx="{x}" cy="{y}" r="23" fill="white" '
            f'stroke="{col}" stroke-width="3"/>')
        label(x, y+8, k, 24, col, 'middle')
        label(a, b, value, 25, col, 'middle', True)
    label(654, 99, heading, 44, serif=True)
    line(655, 171, 714, 171)
    label(735, 180, passed, 26, blue)
    line(655, 226, 714, 226, False)
    label(735, 235, failed, 26, red)
    label(654, 323, f'1 + ({values[5]}) · ({values[6]})', 31, serif=True)
    label(654, 368, f'= {q}', 31, serif=True)
    label(654, 432, f'{q.numerator} ≡ 5  (mod 13)', 30, red, serif=True)
    label(654, 500, squares, 24)
    label(654, 544, '{' + ',  '.join(map(str, residues)) + '}', 30, serif=True)
    add('</svg>')
    (HERE / f'gibbs-{lang}.svg').write_text('\n'.join(content)+'\n', encoding='utf-8')


if __name__ == '__main__':
    for language in ('en', 'ru'):
        render(language)
