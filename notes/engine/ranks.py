"""Taylor coefficients in Q. Prove full rational ranks by fraction-free elimination.
No sampling of analytic functions, no tolerances. V is the common denominator.
"""
from fractions import Fraction as F
from math import gcd,lcm
import itertools as it, json, sys
from functools import cache
from pathlib import Path
def combine(p,r):
    s=p.copy()
    for k,c in r.items():s[k]=s.get(k,0)+c
    return {i:j for i,j in s.items() if j}
def shift(p,k):return {i+k:j for i,j in p.items()}
def integ(p,s=1):return {i+1:F(s*j,i+1) for i,j in p.items()}

def series(d,N):
    q=2*d+1
    # j=y^d (U+V) + (P-y^d)V. (U+V)'=q(P-y^d)j.
    J=[];V=[]
    for k in range(N+1):
        h={} if k else {d:F(1)}
        for a in range(1,min(k,d)+1):
            h=combine(h,shift(V[k-a],d-a))
            h=combine(h,shift(integ(shift(J[k-a],d-a),q),d))
        J.append(h)
        V.append(combine({} if k else {0:F(1)},integ(shift(h,d),-q)))
    assert V[0]=={0:1,q:-1}
    root=[F(1)]
    # coefficient of a(u)^p at u^m. Coefficients already computed stay fixed.
    @cache
    def power(p,m):
        if not m:return F(1)
        if not p:return F(0)
        if p==1:return root[m]
        return sum(power(p//2,i)*power(p-p//2,m-i) for i in range(m+1))
    def at(A,k):
        return sum(c*power(p,k-a) for a in range(k+1) for p,c in A[a].items())
    for k in range(1,N+1):
        # The not-yet-known coefficient multiplies V_0'(1)=-q.
        root.append(F(0))
        z=at(V,k)
        root[k]=z/q;power.cache_clear()
        assert at(V,k)==0
    assert root[1]==F(-2*q,(q-1)*(2*q-1))
    B=[]
    for i in range(d+1):
        h=d+1+i
        A=[integ(shift(t,i),h) for t in J]
        b=[at(A,k) for k in range(N+1)]
        assert b[0]==1 and b[1]==h*(root[1]+F(1,h-1)+F(1,(q-1)*(h+q-1)))
        B.append(b)
    return B,root
def inv(A):
    assert A[0]==1
    w=[F(1)]
    for k in range(1,len(A)):w.append(-sum(A[j]*w[k-j] for j in range(1,k+1)))
    return w
def conv(A,B):return [sum(A[i]*B[k-i] for i in range(k+1)) for k in range(len(A))]
def derive(B):return conv([a*i for i,a in enumerate(B)],inv(B))[1:]
# exact polynomial division by a monic polynomial (ascending order).
def divide(A,B):
    assert B[-1]==1
    a=A[:];n=len(B)-1;out=[0]*(len(a)-n)
    for k in reversed(range(len(out))):
        out[k]=a[n+k]
        for j,c in enumerate(B):a[k+j]-=out[k]*c
    return out,a[:n]
@cache
def cyclo(q):
    f=[-1]+[0]*(q-1)+[1]
    for v in range(1,q):
        if q%v==0:
            f,r=divide(f,cyclo(v));assert not any(r)
    return f
def normalize(v):
    g=lcm(*(a.denominator for a in v))
    w=[int(a*g) for a in v]
    h=gcd(*w) or 1
    return [a//h for a in w]
def rank(rows):
    pivots={};idx=[]
    for k,v in enumerate(rows):
        z=normalize(v)
        for j in sorted(pivots):
            if z[j]:
                b=pivots[j]
                z=normalize([b[j]*w-z[j]*t for w,t in zip(z,b)])
        if any(z):
            j=next(i for i,t in enumerate(z) if t)
            pivots[j]=z;idx.append(k)
        if len(idx)==len(z):break
    return idx
def proof(d,N):
    B,root=series(d,N);q=2*d+1;phi=cyclo(q);p=len(phi)-1
    assert B[d]==[1]+[0]*N
    H=rank([[1]*(d+1),*zip(*(derive(b) for b in B))])
    columns=[]
    for i,j in it.combinations_with_replacement(range(d+1),2):
        C=conv(B[i],B[j]);I=inv(C)
        col=[]
        for k in range(N+1):
            # omega^(h_i+h_j) C(u/omega)/C(u) reduced modulo Phi_q.
            poly=[F(0)]*q
            for a in range(k+1):
                poly[(2*d+2+i+j-a)%q]+=C[a]*I[k-a]
            col+=divide(poly,phi)[1]
        columns.append(col)
    R=rank(zip(*columns))
    print('radius',d,'depth',N,'log',len(H),'/',d+1,'mixed',len(R),'/',len(columns),'order',max(R)//p,flush=True)
    return dict(radius=d,depth=N,root=list(map(str,root)),B=[list(map(str,b)) for b in B],log_pivots=H,second_pivots=R,phi=phi,full=len(H)==d+1 and len(R)==len(columns))
if __name__=='__main__':
    D=int(sys.argv[1]) if len(sys.argv)>1 else 7
    out=[proof(d,d+3) for d in range(1,D+1)]
    Path('ranks.json').write_text(json.dumps(out,indent=1)+'\n')
    assert all(a['full'] for a in out)
