from math import comb
import sympy as S
x=S.symbols("x")
P=lambda i:S.Poly(i,x,domain=S.ZZ)
A={-1:P(1),0:P(1)}
B={-1:P(1),0:P(0)}
C={0:P(0)}
def generate(N):
 for n in range(1,N+1):
    for D,F,G in [(A,A,A),(B,A,B),(C,B,B)]:
       D[n]=P(x)*sum(comb(n-1,j)*max(j,1)*max(n-1-j,1)*F[j-1]*G[n-2-j] for j in range(n))
if __name__=='__main__':
 generate(60)
 for n in range(1,61):
    det=(A[n]*C[n]-B[n]**2)*(-1)**(n+1)
    signs=lambda P: "".join("+" if i>0 else "-" if i<0 else "." for i in P.all_coeffs()).rstrip(".")
    real=lambda p: "" if p.count_roots(-S.oo,0)==sum(i!=0 for i in p.all_coeffs())-1+(p.nth(0)==0) else "!"
    print(n," ".join(signs(p) + (real(p) if n<45 and p else "") for p in [A[n],B[n],C[n],det]))
