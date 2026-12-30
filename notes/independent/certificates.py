"""Prove the all-real conjecture on a finite range by exact sign bracketing.
Input coefficients come from the generating-function method in asymptotics.py.
No floating point sign decisions are used.
"""
from asymptotics import calc
from math import comb, isqrt
import sys

def certify(n,coeff):
    # Transform to z=x/(1-x), so the roots in question are positive.
    p=coeff[::-1]
    d=(n-2)//3
    h=[sum(comb(d-k,i-k)*p[k] for k in range(i+1)) for i in range(d+1)]
    assert len(h)==d+1==len(p) and h[-1]
    assert all(a*b<0 for a,b in zip(h,h[1:]))
    # Evaluate at rational approximations of sqrt(|h[i-1]/h[i+1]|).
    bits=32
    tests=[(0,1)]
    for i in range(1,d):
        a,b=abs(h[i-1]),abs(h[i+1])
        offset=bits-(a.bit_length()-b.bit_length())//2
        u=isqrt((a<<max(2*offset,0))//(b<<max(-2*offset,0)))
        v=1<<max(offset,0)
        u<<=max(-offset,0)
        assert u*tests[-1][1]>v*tests[-1][0]
        tests.append((u,v))
    tests.append((1,0))
    # Evaluate between these points as well. The raw guesses need not
    # interlace the roots. The count itself is a certificate.
    sign=lambda a:(a>0)-(a<0)
    changes=0
    previous=sign(h[0])
    def test(u,v):
        nonlocal changes,previous
        val,powv=h[-1],1
        for a in reversed(h[:-1]):
            powv*=v
            val=val*u+a*powv
        if val:
            changes+=sign(val)!=previous
            previous=sign(val)
    for i,(u,v) in enumerate(tests[1:-1],1):
        w,t=tests[i-1]
        if w:
            for j in (1,2,3):
                test((4-j)*w*v+j*u*t,4*v*t)
        test(u,v)
    changes+=previous!=sign(h[-1])
    assert changes==d,(n,changes,d)
    return d

if __name__=='__main__':
    N=int(sys.argv[1]) if len(sys.argv)>1 else 150
    for n,c in calc(N):
        d=certify(n,c)
        print(n,d)
