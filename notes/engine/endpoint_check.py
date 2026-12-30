"""Cross-check the radius-one determinant by interpolation with direct integer orders.
The recurrence uses first arrival on the path rather than division by V.
"""
from math import comb
from pathlib import Path
import sys
sys.path.insert(0,'../independent')
from asymptotics import calc

def compare(N):
    coeffs=dict(calc(N))
    # U_i is i! times the single-end scalar series of total weight,
    # V_i is i! times the series requiring the first seat to be occupied.
    # Below, L_i,R_i contain the contribution of a side with i available
    # positions before we remove the first vertex's neighbor.
    terms=[[]]
    for n in range(1,N+1):
        k=n-1
        terms.append([(i,k-i,comb(k,i)) for i in range(k//2+1)])
    for x in range(1,(N-2)//3+2):
        L=[1,1];R=[1,0]
        for n in range(1,N+1):
            A=B=C=0
            for i,j,scale in terms[n]:
                a,b,c,d=L[i],L[j],R[i],R[j]
                if i==j:
                    A+=scale*(a*a);B+=scale*(c*a);C+=scale*(c*c)
                else:
                    A+=2*scale*(a*b);B+=scale*(c*b+a*d);C+=2*scale*(c*d)
            A*=x;B*=x;C*=x
            L.append((n+1)*A);R.append((n+1)*B)
            if n>=2 and x<=(n-2)//3+1:
                want=0
                for j in coeffs[n]:want=want*x+j
                assert A*C-B*B==want*x**(n-(n-2)//3),(n,x)
        if x%20==0:print('integer',x,flush=True)
    print('Verified all reduced determinant polynomials for 2 <= n <=',N)
if __name__=='__main__':compare(300)
