"""Run real Lean, audit every declared theorem and reject nonstandard axioms."""
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT=Path(__file__).resolve().parent
LEAN=os.environ.get('LEAN','lean')
ALLOWED={'propext','Quot.sound','Classical.choice'}


def run(*args):
    process=subprocess.run([LEAN,*args],cwd=ROOT.parent,stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT,text=True)
    if process.returncode:
        print(process.stdout,end='')
        raise SystemExit(process.returncode)
    return process.stdout


def main():
    version=run('--version')
    print(version.strip())
    if not re.search(r'version 4\.36\.0\b',version):
        sys.exit('Use Lean 4.36.0 (see lean-toolchain).')
    for file in ('Septuple.lean','Konavle.lean','Revision.lean','Division.lean','Odd.lean','Residual.lean'):
        code=(ROOT/file).read_text()
        if re.search(r'\b(sorry|axiom|admit|native_decide|unsafe|implemented_by)\b',code):
            sys.exit(f'Unexpected declaration or placeholder in {file}.')
        names=set(re.findall(r'^theorem (\w+)',code,re.M))
        directives=set(re.findall(r'^#print axioms (\w+)',code,re.M))
        if not names or names!=directives:
            sys.exit(f'Check #print coverage in {file}: {names ^ directives}')
        output=run('formal/'+file)
        print(output,end='')
        if 'warning:' in output or 'error:' in output:
            sys.exit('Unexpected diagnostics.')
        reports=re.findall(r"'([^']+)' (?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)",output)
        if {n.rsplit('.',1)[-1] for n,_ in reports}!=names:
            sys.exit('Missing or unknown #print axioms output.')
        for name,axioms in reports:
            if axioms and not {x.strip() for x in axioms.split(',')}<=ALLOWED:
                sys.exit(f'{name} uses unexpected axioms: {axioms}')
        print(f'{file}: {len(names)} theorem audits passed.')


if __name__=='__main__':
    main()
