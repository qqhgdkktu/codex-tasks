"""Compile the nine algebraic steps and check all transitive axiom reports."""
from pathlib import Path
import os,re,subprocess

if not __debug__:
    raise RuntimeError("Enable assertions")
file = Path(__file__).with_name('Affine.lean')
code = file.read_text()
lean = os.environ.get('LEAN','lean')
version = subprocess.check_output([lean,'--version'],text=True)
assert 'version 4.36.0,' in version
print(version.strip())
assert not re.search(r'\b(axiom|sorry|admit|unsafe|native_decide|implemented_by)\b',code)
names = set(re.findall(r'^theorem (\w+)',code,re.M))
assert len(names)==9 and names==set(re.findall(r'^#print axioms (\w+)',code,re.M))
out = subprocess.check_output([lean,str(file)],text=True,stderr=subprocess.STDOUT)
print(out,end='')
assert 'warning:' not in out and 'error:' not in out
seen = set()
for line in out.splitlines():
    match = re.fullmatch(r"'Affine\.(\w+)' (?:depends on axioms: \[(.*)\]|does not depend on any axioms)",line)
    assert match, line
    name,axioms = match.groups()
    assert name not in seen
    seen.add(name)
    if axioms:
        assert set(axioms.split(', ')) <= {'propext','Quot.sound','Classical.choice'}
assert seen==names
print('Audit passed for all nine declarations.')
