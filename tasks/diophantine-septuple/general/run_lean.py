"""Clean two-file Lean build. Print definitions, types and postulate audit."""
from pathlib import Path
import os,subprocess,re,sys,tempfile
root=Path(__file__).resolve().parents[1]
lean=sys.argv[1] if len(sys.argv)>1 else 'lean'
names=['sample_valid','split_pair','centre_factorization','polar_identity','remove_square',
       'companion_edge','companion_mutual','companion_constants']
with tempfile.TemporaryDirectory() as tmp:
    env=dict(os.environ,LEAN_PATH=tmp)
    def run(*cmd):
        p=subprocess.run([lean,*cmd],cwd=root,env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        if p.returncode!=0 or 'sorryAx' in p.stdout or 'warning:' in p.stdout:
            raise RuntimeError(p.stdout)
        return p.stdout
    print(run('--version').strip())
    d=Path(tmp)/'formal'
    d.mkdir()
    print(run('-o',str(d/'Septuple.olean'),'formal/Septuple.lean'),end='')
    main=(root/'general/General.lean').read_text()
    if re.search(r'\b(sorry|axiom|admit|native_decide|unsafe|implemented_by)\b',main):raise ValueError('unapproved shortcut')
    probe=Path(tmp)/'Print.lean'
    probe.write_text(main+'\n#print General.sample\n#print Septuple.Edge\n#print Septuple.Tuple\n'+
                     ''.join('#print General.'+x+'\n' for x in names))
    log=run('general/General.lean')
    print(log,end='')
    for name in names:
        tag="'General."+name+"' depends on axioms: [propext, Classical.choice, Quot.sound]"
        if log.count(tag)!=1:raise ValueError(tag)
    extended=run(str(probe))
    if not all('theorem General.'+n in extended for n in names):raise ValueError('missing declaration')
    print('Checked #print output for all',len(names),'theorems. No extra axioms.')
    if len(sys.argv)>2:Path(sys.argv[2]).write_text(extended)
