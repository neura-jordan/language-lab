"""Fixed-budget formula search. Learner sees shuffled numeric channels only.
The simulator and the label audit are separate. No signs from floating point.
"""
import itertools as it, fractions as fr, math, random, csv, json, collections as co, sys
import sympy as sp
from pathlib import Path
from functools import reduce
F=fr.Fraction
def model(d,N):
    # Array counts permutations, exact coefficients of the activity polynomial.
    # A residual path after first choice is independent of the other side.
    fact=[math.factorial(j) for j in range(N+1)]
    sides=[];tables=[{}]
    for n in range(1,N+1):
        j=n-1
        if j<=d:sides.append([(j,0,1)])
        else:
            row=co.Counter()
            for (a,b,k),v in tables[j-d].items():row[a,k]+=v
            sides.append([(a,k,v) for (a,k),v in row.items()])
        out=co.Counter()
        for j in range(n):
            r=n-1-j
            c=fact[n-1]//(fact[max(0,j-d)]*fact[max(0,r-d)])
            for a,k,x in sides[j]:
                for b,l,y in sides[r]:
                    out[a,b,k+l+1]+=x*y*c
        assert sum(out.values())==fact[n] and all(v==out[b,a,k] for (a,b,k),v in out.items())
        tables.append(out)
    return tables

def feed(d,N,seed):
    T=model(d,N)
    keys=list(it.combinations_with_replacement(range(d+1),2))
    random.Random(seed).shuffle(keys)
    def cols(n):
        table=T[n]
        return [tuple(table[i,j,k] for k in range(1,max(z[2] for z in table)+1)) for i,j in keys]
    return keys,cols

def grid(N):
    return sorted({F(1,1<<j) for j in range(1,2*N+2)}|{1-F(1,1<<j) for j in range(1,2*N+2)}|{F(j,64) for j in range(1,64)})
def vals(c,t):
    a=0;b=1
    for v in reversed(c):
        a=a*t.numerator+v*b;b*=t.denominator
    return a
def measurements(polys,g):
    return [[vals(c,t) for t in g] for c in polys]
def mul(ids,M):
    if len(ids)==1:return M[ids[0]]
    return [math.prod(row) for row in zip(*(M[i] for i in ids))]
def exps(ids,m):
    return tuple(ids.count(i) for i in range(m))
def changes(a,b):
    old=0;hits=0
    for x,y in zip(a,b):
        if x!=y:
            z=1 if x>y else -1
            hits+=old!=0 and z!=old;old=z
    return hits
def discover(sample):
    # Objective: repeated sign changes as an external control varies.
    m=len(sample[0]);history=[]; ledger=[]; accepted=[]
    for k in (1,2):
        names=list(it.combinations_with_replacement(range(m),k))
        results=[{p:mul(p,M) for p in names} for M in sample]
        off=len(ledger)
        for p,q in it.combinations(names,2):
            score=tuple(changes(M[p],M[q]) for M in results)
            ledger.append((p,q,score))
            if min(score)>=2:accepted.append((p,q))
        history.append(dict(degree=k,evaluated=len(ledger)-off,peak=max(min(s) for _,_,s in ledger[off:]),accepted=len(accepted)))
        if accepted:break
    # Learn which exponent substitutions preserve the property.
    # Null directions are learned from the successful expressions alone.
    R=sp.Matrix([[a-b for a,b in zip(exps(p,m),exps(q,m))] for p,q in accepted])
    laws=R.nullspace() if accepted else [sp.eye(m)[:,i] for i in range(m)]
    directions=[[int(g*v[i]) for i in range(m)] for v in laws for g in [math.lcm(*(int(u.q) for u in v))]]
    return history,ledger,directions

def signature(p,basis):return tuple(sum(v[i] for i in p) for v in basis)
def check(m,k,basis):
    groups=co.defaultdict(list)
    for p in it.combinations_with_replacement(range(m),k):groups[signature(p,basis)].append(p)
    return [(a,b) for ps in groups.values() for a,b in it.combinations(ps,2) if not set(a).intersection(b)]
def run(d):
    # Training and test cases do not share lengths. No selection on held-out scores.
    h=2*d+1
    ns=[6*h+1,7*h+2,8*h+3];test=[11*h+2,14*h+1,17*h+4]
    keys,cols=feed(d,max(test),137+d);m=len(keys)
    train=[measurements(cols(n),grid(n)) for n in ns]
    hist,ledger,basis=discover(train)
    print("radius",d,hist,"constraints",len(basis),flush=True)
    qc=check(m,2,basis)
    pred=check(m,3,basis)
    rng=random.Random(7919+d)
    cand=list(it.combinations_with_replacement(range(m),3))
    # Same count of random comparisons with no common factor.
    controls=set()
    while len(controls)<len(pred):
        p,q=sorted(rng.sample(cand,2))
        if set(p).isdisjoint(q):controls.add((p,q))
    pairs=pred+sorted(controls)
    scores=[[] for _ in pairs]
    for n in test:
        V=measurements(cols(n),grid(n)); cache={}
        for p in set(it.chain.from_iterable(pairs)):cache[p]=mul(p,V)
        for s,(p,q) in zip(scores,pairs):s.append(changes(cache[p],cache[q]))
    # Decode only after training, prediction and scoring.
    def balanced(p,q):return sorted(it.chain(*(keys[i] for i in p)))==sorted(it.chain(*(keys[i] for i in q)))
    def summ(vals):
        return dict(n=len(vals),repeated=sum(min(x)>=2 for x in vals),worst=min(map(min,vals),default=None),total=sum(map(sum,vals)))
    info=dict(radius=d,channels=keys,training=ns,test=test,stages=hist,basis=basis,heldout=summ(scores[:len(pred)]),random=summ(scores[len(pred):]),quadPred=len(qc),quadBalanced=sum(balanced(p,q) for p,q in qc),cubicBalanced=sum(balanced(p,q) for p,q in pred))
    print("test",info["heldout"],"random",info["random"],"balanced",info["quadBalanced"],info["cubicBalanced"],flush=True)
    with open(f"r{d}.csv","w") as f:
        wr=csv.writer(f);wr.writerow(['sample','left','right','flips1','flips2','flips3','balanced'])
        for p,q,s in ledger:wr.writerow(['fit',p,q,*s,int(balanced(p,q))])
        for i,((p,q),s) in enumerate(zip(pairs,scores)):wr.writerow(['test' if i<len(pred) else 'random',p,q,*s,int(balanced(p,q))])
    return info
if __name__=='__main__':
    records=[run(d) for d in ([int(a) for a in sys.argv[1:]] or [2,3,4,5])]
    Path('trials.json').write_text(json.dumps(records,indent=2)+'\n')
