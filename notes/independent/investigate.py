from explore import *
generate(48)
for n in range(2,42):
 d=(A[n]*C[n]-B[n]**2)*(-1)**(n+1)
 d=P(sum(d.nth(k)*x**(k-min(i[0] for i in d.monoms())) for k in range(min(i[0] for i in d.monoms()),n+1)))
 print(n,d.degree(),d.count_roots(0,1),d.count_roots(1,S.oo),d.shift(1).all_coeffs()[-2:])
