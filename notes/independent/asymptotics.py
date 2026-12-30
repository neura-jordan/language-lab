"""Independent numerical tests of both endpoint regimes.
The coefficients here come from a linear convolution against V, with exact
integer arithmetic after multiplying through by n!, not first-choice recursion.
"""
from math import comb
import mpmath as mp
from collections import defaultdict
import sys

def addterm(D, P, c, shift=0):
    for k,v in P.items():
        D[k+shift]+=c*v

def calc(N):
    matrices=[[],[],[]]
    for n in range(N+1):
        c= (1-n) if n%2==0 else 0
        for mats,init in zip(matrices,[{(n+1)//2:1},{0:int(n==0)},{n//2:c}]):
            d=defaultdict(int,init)
            for k in range(2,n+1):
                addterm(d,mats[n-k],comb(n,k)*(k-1),k//2)
            mats.append(dict((j,k) for j,k in d.items() if k))
    for n in range(2,N+1):
        a,e,d=[m[n] for m in matrices]
        f=defaultdict(int)
        for k,v in a.items():addterm(f,d,v,k)
        for k,v in e.items():addterm(f,e,-v,k)
        assert max(f)==n
        yield n,[f[i] for i in range(n,n-(n-2)//3-1,-1)]

def lower_limit(n):
    q=(n+1)%3
    g=lambda u: mp.exp(-1.5*u)+2*mp.cos(mp.sqrt(3)*u/2+2*mp.pi*q/3)
    u=mp.findroot(g,([1.9,6.0,4.2][q]))
    return 125*u**3/9

def upper(n,j=1):return 4*mp.mpf(j/(j+1))**n*(1+mp.mpf(8*j+4)/n)

def lower(n):return lower_limit(n)/n**3

def rough(n,coeff):
    mp.mp.dps=2*n+40
    f=lambda t:mp.polyval(coeff,t)
    x0=lower(n)
    x1=upper(n)
    y0=mp.findroot(lambda z: f(x0*z)/f(x0),(.8,1.01),tol=1e-25)
    y1=mp.findroot(lambda z: f(1-x1*z)/f(1-x1),(.8,1.01),tol=1e-25)
    return [mp.nstr(t,10) for t in [y0,y1]]

if __name__=='__main__':
    N=int(sys.argv[1]) if len(sys.argv)>1 else 180
    print('n     ratio at smallest root    ratio for (1-largest root)')
    for n,c in calc(N):
        if n>=30 and n%30<=2:
            print(n,*rough(n,c))
