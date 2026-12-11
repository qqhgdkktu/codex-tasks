"""Check the published intervals, or regenerate one from the spectral program.

A log comparison catches transcription errors. Only --rerun rebuilds a state.
The scaled endpoints are outward bounds, in bits, from Table 1.
"""
import argparse
from fractions import Fraction as F
import json
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
# q, precision, retained output levels, lower, upper
CASES = {
    '2055': ('411/2000', 256, 453, '3.63e-44', '3.64e-44'),
    '2072': ('259/1250', 448, 864, '6.33e-96', '6.34e-96'),
    '2084': ('521/2500', 736, 1620, '6.37e-189', '6.38e-189'),
    '2085': ('417/2000', 864, 1950, '7.15e-227', '7.16e-227'),
}
NUMBER = r'-?\d+(?:\.\d+)?(?:e[+-]?\d+)?'


def ball(display):
    m = re.fullmatch(rf'\[({NUMBER}) \+/- ({NUMBER})\]', display)
    if not m or F(m[2]) < 0:
        raise ValueError(f'Bad interval: {display}')
    mid, rad = map(F, m.groups())
    return mid-rad, mid+rad


def verify(case, transcript):
    q, precision, levels, small, large = CASES[case]
    rows = transcript.splitlines()
    info, = [json.loads(s) for s in rows if s.startswith('{')]
    if (info['q'], info['precision'], info['flint']) != (q, precision, '0.9.0'):
        raise ValueError(f'{case}: parameters')
    if F(q) != F(int(case), 10000):
        raise ValueError(f'{case}: normalization')
    lo, hi = ball(info['Ic'])
    if not (F(small) < lo <= hi < F(large) and info['positive'] is (lo>0)):
        raise ValueError(f'{case}: insufficient enclosure')
    deficits = [ball(s.split('<= ')[1]) for s in rows if s.startswith('trace deficit <= ')]
    if len(deficits)!=2 or not all(0<=l<=h<F('0.1') for l,h in deficits):
        raise ValueError(f'{case}: trace deficit')
    if case == '2085' and (max(hi for _,hi in deficits) > F('3e-238')
                           or lo*10**243 <= 71500000000000000):
        raise ValueError(f'{case}: scalar entropy budget')
    prefix = 'retained=' if case=='2055' else 'factor rank='
    dims = [int(s.split(',')[0].split('=')[1]) for s in rows if prefix in s]
    if dims != [levels//3, 2*levels//3]*3:
        raise ValueError(f'{case}: sectors')
    return info['Ic']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rerun',choices=CASES)
    args = parser.parse_args()
    if args.rerun:
        job = subprocess.Popen([sys.executable,'-u',str(ROOT/'audit/spectrum.py'),
                                '--case',args.rerun],text=True,stdout=subprocess.PIPE)
        lines = []
        for line in job.stdout:
            print(line,end='',flush=True)
            lines.append(line)
        if job.wait():
            raise SystemExit('Spectral calculation failed.')
        verify(args.rerun, ''.join(lines))
        print('Recomputed enclosure satisfies Table 1.')
    else:
        for case in CASES:
            log = (ROOT/'evidence'/f'{case}.log').read_text()
            print(case, verify(case, log))
        print('Log checks only. Use --rerun CASE for a fresh calculation.')


if __name__ == '__main__':
    main()
