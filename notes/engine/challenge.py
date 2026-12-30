"""Stress-test the selected formulas and alternatives on another unused length.
Decodes labels to design stronger controls. Strict label match is not required.
"""
import json, csv,random,ast, math, itertools as it, sympy as sp
from fractions import Fraction as F
from search import feed,changes,discover,signature,mul,measurements,model
from collections import Counter,defaultdict
def brute(d,n):
    tally=Counter()
    for order in it.permutations(range(n)):
        picked=[]
        for i in order:
            if all(abs(i-j)>d for j in picked):picked.append(i)
        tally[min(picked),n-1-max(picked),len(picked)]+=1
    return tally
def check(d,rec,wr):
    n=20*(2*d+1)+1
    assert n not in rec['test']+rec['training']+[rec['validation']]
    keys,cols=feed(d,n,137+d)
    assert [list(k) for k in keys]==rec['channels']
    # Test equality of the full learned subspace with the endpoint incidence span.
    m=len(keys); incidence=[[p.count(i) for p in keys] for i in range(d+1)]
    A=sp.Matrix(rec['basis']);B=sp.Matrix(incidence)
    assert A.rank()==B.rank()==A.col_join(B).rank()==d+1
    T=model(d,8)
    for v in range(1,9):assert T[v]==brute(d,v)
    labels=[sum(k) for k in keys]
    def total(p):return sum(labels[i] for i in p)
    def disjoint(p,q):return set(p).isdisjoint(q)
    groups=defaultdict(list)
    for p in it.combinations_with_replacement(range(m),3):groups[total(p)].append(p)
    with open(f'r{d}.csv') as f:rows=list(csv.DictReader(f))
    picked=[(ast.literal_eval(r['left']),ast.literal_eval(r['right'])) for r in rows if r['sample']=='test']
    # For each picked comparison keep the left factor product unchanged,
    # and choose another disjoint right product with the same sum of labels.
    rng=random.Random(923+d)
    tests=[]
    for p,q in picked:
        assert total(p)==total(q)
        possible=[r for r in groups[total(p)] if disjoint(p,r) and signature(r,incidence)!=signature(p,incidence)]
        tests.append((p,q,rng.choice(possible) if possible else None))
    grid=sorted({F(j,256) for j in range(1,256)}|{F(1,2**j) for j in range(1,41)}|{1-F(1,2**j) for j in range(1,41)})
    V=measurements(cols(n),grid)
    cache={p:mul(p,V) for p in set(it.chain.from_iterable(tests)) if p}
    a=b=k=0
    for p,q,r in tests:
        score=changes(cache[p],cache[q]); other=changes(cache[p],cache[r]) if r else None
        wr.writerow([d,n,p,q,r,score,other])
        if r:
            a+=score>=2;b+=other>=2;k+=1
    print(d,n,'paired',k,'of',len(tests),'picked',a,'alternative',b,'grid',len(grid),flush=True)
with open('challenge.csv','w') as f:
    wr=csv.writer(f);wr.writerow(['radius','n','left','right','substitute','score','alternative_score'])
    for r in json.load(open('trials.json')):check(r['radius'],r,wr)
