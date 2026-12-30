"""Short independent rational bound on odd steps for a hypothetical mark-free cycle.
No large weighted residue enumeration. Requires the minimum bound from Theorem 1.
"""
from fractions import Fraction as F
from collections import defaultdict
B=1<<154
C=1+F(1,3*B)
scale=1<<48
def profiles(R,h):
    # key = odd count, trailing ones, rounded upper weight
    p={(0,0,scale):1}
    top=bottom=1
    values=[]
    for j in range(1,h+1):
        top*=2*R.numerator;bottom*=R.denominator
        bound={}
        nxt=defaultdict(int)
        for (a,r,w),count in p.items():
            for v in range(2):
                if r==2 and v:continue
                b=a+v
                if b not in bound:bound[b]=scale-((top*scale)//(bottom*3**b))
                u=min(w,bound[b])
                if u>0:nxt[b,r+1 if v else 0,u]+=count
        p=nxt
        values.append((j,sum(p.values()),sum(k[2]*v for k,v in p.items())))
    return [None]+values
def sum_positive(A,m,h):
    # A_i = max_{0<=k<h} D^k / x_{i+k}; P_i = A_i - D A_{i+1}.
    # Weighted interval [B,B+2^j) has mass <= S_j. Prefix weight
    # computed at h stays valid under each 111-free continuation.
    def u(j):return F(1, B if j==m else B+2**(j-1))
    return (sum((u(j)-u(j+1))*A[j][2] for j in range(m,h))+F(14*A[h][2],2**h))/scale
def estimate(m):
    def U(i):
        r=F(2)**i
        while r>1:r/=3
        while 3*r<=1:r*=3
        return r
    v={i:U(i) for i in range(1-m,m)}
    return C**(m-1)*max(sum(v[i-j] for i in range(m)) for j in range(m))/m
def logs(z):
    p=2*sum(z**i/i for i in range(1,401,2))
    return p,p+2*z**401/(401*(1-z*z))
l2,h2=logs(F(1,3));l3,h3=logs(F(1,2))
def lower(v):return 3*(v[0]*l2-v[1]*h3)
def upper(v):return 3*(v[0]*h2-v[1]*l3)
def best(t):
    U=(2,1);V=(1,1)
    for _ in range(1200):
        W=tuple(a+b for a,b in zip(U,V))
        if upper(W)<0:V=W
        elif lower(W)>t:U=W
        else:
            assert lower(W)>0 and upper(W)<=t
            assert U[0]*V[1]-V[0]*U[1]==1 and lower(U)>t and upper(V)<0
            return U,V,W
    raise AssertionError
def result(R,h=204,m=110,b=19):
    D=C*R
    assert 0<D<1 and h>=b
    A=profiles(R,h)
    S=sum_positive(A,m,h)
    # A_i >= D^(b-1) times the largest reciprocal of a consecutive b-block.
    O=F(3,4)*estimate(b)*S/(D**(b-1)*(1-D))
    U,V,W=best(O)
    print(R,h,m,b,'A',float(S/(1-D)),'O',float(O),'U',U,'V',V,'q>=',W[1],flush=True)
    return O,U,V,W,A
if __name__=='__main__':
    import sys
    if len(sys.argv)>1:
        for n in sys.argv[1:]:result(1-F(int(n),1000000))
    else:
        O,U,V,W,A=result(F(998837,1000000))
        print('O upper in units 1e-41',-(-O*10**41//1),'3 Lambda(U) lower',lower(U)*10**41//1,'3 Lambda(V) upper',-(-upper(V)*10**41//1))
        for j in [110,140,154,178,204]:print(*A[j])
