"""Cross-check the two recursions against direct permutation enumeration."""
from itertools import permutations
from collections import Counter
from explore import A,B,C,generate
from asymptotics import calc

def direct(n):
    a,b,c=Counter(),Counter(),Counter()
    for order in permutations(range(n)):
        selected=set()
        for v in order:
            if v-1 not in selected and v+1 not in selected:
                selected.add(v)
        k=len(selected)
        a[k]+=1
        b[k]+=int(0 in selected)
        c[k]+=int(0 in selected and n-1 in selected)
    return a,b,c

generate(41)
for n,coefs in calc(41):
    if n<=9:
        for counted,rec in zip(direct(n),(A,B,C)):
            assert all(counted[k]==rec[n].nth(k) for k in range(n+1))
        print('Permutation check passed',n)
    direct_poly=A[n]*C[n]-B[n]**2
    all_coefs=coefs+[0]*(n+1-len(coefs))
    assert all(direct_poly.nth(k)==all_coefs[n-k] for k in range(n+1))
print('Agreement of two recursions from 2 through 41')
