# A transition in the endpoint sign rule

This additional observation was developed after the literature check. At x=1 the standard parity sign for blocking random sequential adsorption on a bipartite graph was proved by Penrose and Sudbury (2005, Theorem 5). Our calculation gives the following statement for paths as n grows.

* At every fixed x in (0,1), both covariance signs occur infinitely often even when n is restricted to either parity class.
* At every fixed x >= 1 the sign is eventually (-1)^{n+1}. The decay for x=1 is factorial, whereas for x>1 it is exponential.

## Proof

For x in (0,1) the cosine from frozen.md advances by 2 theta along a parity class. If theta/pi is irrational, these phases are dense modulo 2 pi. Otherwise the phases form a regularly spaced set of at least three points since theta/pi lies strictly between 2/3 and 1. Such a set has cosine values of both signs. In either case there are infinitely many indices with cosine bounded away from zero in both directions, proving the claim.

At x=1 the three generating functions reduce to 1/(1-t), e^{-t}/(1-t), and (1+Q)/2, with Q=e^{-2t}(1+t)/(1-t). For n>=1 this gives A_n=1, E_n=sum_{k=0}^n(-1)^k/k! and D_n=sum_{k=0}^n(-2)^k/k! - (-2)^n/(2 n!). Subtracting E_n^2 and estimating the exponential tails gives

    F_n = (-1)^{n+1} 2^{n-1}/n! (1+O(1/n)).

For x>1 put lambda=atanh(1/s)>0. The poles now solve t=coth(t+lambda), or equivalently t=tanh(t+lambda+i pi/2). There are two real roots r>1 and -R<-1, with r of least modulus by the same positive-coefficient argument used in frozen.md. Existence and uniqueness on each branch follow from the strict increase of t-coth(t+lambda) on each side of -lambda and its limiting values. As before all poles are simple.

To show that -R is the unique second pole in modulus, write any upper nonreal pole as t=u+iv. The separated equations are

    u=v sinh(2(u+lambda))/(-sin(2v)),
    cosh(2(u+lambda))=cos(2v)-sin(2v)/v,      -sin(2v)>0.

Thus u< -lambda, and -cot(v)>v follows from the last equality and the strict inequality cosh(2(u+lambda))>1. This forces v>3pi/4. Write U=-u and rho=|t|. Taking moduli gives

    lambda = U-(1/2) atanh(2U/(rho^2+1)).

The right side, as a function of U in [0,rho], has derivative at least 1-(rho^2+1)/(rho^2-1)^2>0 since rho>sqrt(3). Thus lambda < rho-atanh(1/rho). On the negative real pole lambda=R-atanh(1/R), and the last function is strictly increasing, so rho>R.

Take the first two pole contributions to H as in frozen.md. The corresponding h(r) and h(-R) are positive, since V(0)=1 and these are the first simple roots along the respective rays. L(r)>0 and L(-R)=cosh(R)-s sinh(R)<0 since R>lambda. Thus the mixed coefficient K=h(r)h(-R)(L(r)-L(-R))^2/(L(r)L(-R)) is strictly negative. It follows that

    F_n/A_n^2 = (K/(h(r)L(r))^2) (-r/R)^n (1+o(1)),

by separating the analytic remainder on a slightly larger circle. QED.
