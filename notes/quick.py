"""Verify the archive, finite endpoint counts, ranks and supplied summary ledgers."""
from pathlib import Path
import ast,csv,hashlib,itertools as it,json,subprocess,sys,os
here=Path(__file__).resolve().parent
os.chdir(here)
if not __debug__:raise RuntimeError("Enable assertions for verification.")
for line in Path('MANIFEST.sha256').read_text().splitlines():
    h,path=line.split('  ',1)
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==h,path
print('File hashes agree.',flush=True)
def replay(folder,args,record):
    r=subprocess.run([sys.executable,'-B',*args],cwd=folder,stdout=subprocess.PIPE,check=True)
    assert r.stdout.decode().splitlines()==Path(folder,record).read_text().splitlines(),args
    print('Verified',record,flush=True)
replay('independent',['certificates.py','300'],'certificates.out')
replay('engine',['verify_ranks.py'],'verify_ranks.log')
sys.path.insert(0,'engine')
import ranks
for r in json.loads(Path('engine/ranks.json').read_text()):
    assert ranks.proof(r['radius'],r['depth'])==r and r['full']
import sympy as sp
n=k=hits=rand=0
for rec in json.loads(Path('engine/trials.json').read_text()):
    d=rec['radius'];keys=rec['channels'];basis=sp.Matrix(rec['basis'])
    incidence=sp.Matrix([[p.count(j) for p in keys] for j in range(d+1)])
    assert basis.rank()==incidence.rank()==basis.col_join(incidence).rank()==d+1
    rows=list(csv.DictReader(open(f'engine/r{d}.csv')))
    for name in ['test','random']:
        group=[r for r in rows if r['sample']==name]
        score=sum(min(int(r['flips'+str(i)]) for i in (1,2,3))>=2 for r in group)
        if name=='test':
            n+=len(group);hits+=score
            for r in group:
                p,q=map(ast.literal_eval,(r['left'],r['right']))
                assert sorted(it.chain(*(keys[j] for j in p)))==sorted(it.chain(*(keys[j] for j in q)))
        else:k+=len(group);rand+=score
assert (n,hits,k,rand)==(530,530,530,4)
cases=[r for r in csv.DictReader(open('engine/challenge.csv')) if r['substitute']]
assert len(cases)==529 and sum(int(r['score'])>=2 for r in cases)==529
assert sum(int(r['alternative_score'])>=2 for r in cases)==154
print('Trial summaries verified, including matched controls.',flush=True)
subprocess.run([sys.executable,'-B','checks.py','--full'],cwd='collatz',check=True)
for f in ['ns/Fluid.log','collatz/Lifting.log']:
    t=Path(f).read_text()
    assert 'sorryAx' not in t and 'error:' not in t
print('Recorded Lean transcripts contain no placeholders. Rerun Lean for proof checking.')
