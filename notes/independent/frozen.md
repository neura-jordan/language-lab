# How often can size bias reverse the endpoint correlation in random greedy parking?

## Question and answer

Take the path on n >= 2 vertices. Visit them in uniform random order and accept a vertex when neither neighbor has already been accepted. Let M be the final number accepted and X and Y the two endpoint indicators. For x > 0, reweight each order by x^M, then normalize. How many times can the sign of Cov_x(X,Y) flip as x increases from 0 to 1?

**Theorem.** Let N_n count the distinct sign changes in (0,1). Then

    N_n <= floor((n-2)/3),        N_n/n -> 1/3.

There is a limiting distribution. For 0 < a < b < 1 the number in (a,b) is

    (n/pi)(theta(b)-theta(a)) + o(n),

where theta(x) is the argument in (2 pi/3, pi) of the unique root p of

    p = tanh(p + atanh(sqrt(x))),      0 < Im p < pi/2.

This function is strictly increasing onto that whole angle interval. All but o(n) of the possible nonzero roots of the covariance numerator, counted with multiplicity, are simple zeros in (0,1).

## Proof

Write A_n = E[x^M], B_n = E[x^M X], C_n = E[x^M XY], where E uses the original uniform order. Define E_n = A_n-B_n and D_n = A_n-2B_n+C_n. The required covariance equals F_n/A_n^2 where

    F_n = A_n C_n - B_n^2 = A_n D_n - E_n^2.

The accepted set is maximal independent. Its m closed neighborhoods cover the path, each having at most 3 vertices and each selected endpoint reducing that bound by one. Thus A_n, B_n, C_n are divisible by x to powers ceil(n/3), ceil((n+1)/3), ceil((n+2)/3) respectively. Also deg F_n <= n. For even n this follows from the size bound n/2. For odd n, the unique largest set includes both endpoints, so the term of degree n+1 cancels. In fact its degree is exactly n. For even n, a maximum set can have either specified endpoint empty but never both, so the highest contribution in A_n D_n - E_n^2 comes from -E_n^2. For odd n, a set of size (n-1)/2 omits both endpoints (take even positions), so A_n D_n alone contributes the leading term. Each maximal set has positive probability by visiting it first. Removing the guaranteed zero at 0 leaves degree at most

    n - min(ceil(n/3)+ceil((n+2)/3), 2 ceil((n+1)/3)) = floor((n-2)/3).

Use ordinary generating series in z, setting A_0 = 1, B_0 = C_0 = 0. Also assign A_{-1} = B_{-1} = 1. Conditioning on the first vertex accepted splits the remaining active path into two paths whose relative orders are independent and uniform. A side of length -1 means the endpoint was the first vertex, and a side of length zero means its endpoint was blocked. Consequently

    A' = x(1+zA)^2,   B' = x(1+zA)(1+zB),   C' = x(1+zB)^2.

For example, in B' the left side must have its endpoint accepted and the right side is unrestricted. Put s=sqrt(x), t=sz and define

    W = cosh(t)+sinh(t)/s,   V = W-zW',   V0 = cosh(t)-t sinh(t),

with primes denoting z derivatives. Then

    A = W'/V,   E = A-B = 1/V,    D = A-2B+C = V0/V.

Indeed W''=xW, V'=-xzW and (V0/V)'=xz^2/V^2. These formulas satisfy A' as above, E'=xz(1+zA)E and D'=xz^2 E^2, with the correct initial values.

For 0<x<1 write lambda = atanh(s). View V as a function of t. Its zeros are exactly the solutions of t=tanh(t+lambda). All are simple by the derivative of this equation at a root, which gives t^2 for the derivative of t-tanh(t+lambda). There is one real root r in (0,1) by strict monotonicity. It has strictly smallest modulus, since

    V(t) = 1 - sum_{j>=2} (j-1) c_j t^j / j!,  c_j=1 for even j and 1/s for odd j.

Equality in the triangle inequality at modulus r forces the arguments of t^2 and t^3 both to be zero.

Here is the ordering of the next poles. For t=u+iv with v>0, separating real and imaginary parts gives

    u = v sinh(2(u+lambda))/sin(2v),
    cosh(2(u+lambda)) = sin(2v)/v - cos(2v),    sin(2v)>0.

Necessarily u < -lambda, since otherwise the first right side is at least u+lambda. Write U=-u and w=U-lambda>0. Then

    cosh(2w) = sin(2v)/v - cos(2v),
    U = v sinh(2w)/sin(2v),   lambda = U-w,
    U^2 = 1 - 2v cot(2v) - v^2.

The first equation permits w>0 precisely on intervals (alpha_k, k pi + pi/2), k >= 0, where alpha_0=0 and, for k>=1, alpha_k is the unique root of tan(v)=v in (k pi,k pi+pi/2). On each such interval these formulas define a smooth positive lambda(v) since U>w. At its left end lambda tends to 0 and at its right end to infinity. Differentiating t=tanh(t+lambda) on the parametrized curve gives 1 = Im(t^{-2}-1) lambda'(v), and Im(t^{-2}-1)=2Uv/|t|^4>0. This proves uniqueness on each interval.

Let p=-U+iv denote the first upper root, with v in (0,pi/2), and rho=|p|. Taking moduli in exp(2(t+lambda))=(1+t)/(1-t) yields

    w = (1/4) log(1+4U/((U-1)^2+v^2)) <= U/((U-1)^2+v^2).

For U>=2, U^2-lambda^2 < 2Uw <= 8. For U<2 it is below 4. Therefore rho^2 < lambda^2 + 8 + pi^2/4. Every higher upper root has squared modulus above lambda^2+(5pi/4)^2 since alpha_1>5pi/4. So p and its conjugate are the next two poles.

Set theta=arg p. Since dp/dlambda=p^{-2}-1,

    d theta/dlambda = v (rho^4+v^2-3U^2)/rho^6.

Using U^2 above, the parenthesis times sin^2(h), h=2v, is h^2+h sin(h) cos(h)-2 sin^2(h). This has zero value and derivative at zero, and second derivative 4 sin(h)(sin(h)-h cos(h))>0 on (0,pi). Thus theta increases strictly. At v tending to 0 the formula for U^2 gives U/v -> 1/sqrt(3), and at v tending to pi/2 we have U -> infinity. Hence theta ranges from 2pi/3 to pi.

For the key cancellation, group the three series in a symmetric matrix

    H(t) = [[W',1],[1,V0]] / V.

At each pole a, let L(a)=s sinh(a)+cosh(a) be the value of W'. Then L(a)V0(a)=1 because s cosh(a)+sinh(a)=a L(a). Thus its numerator at a is a rank-one matrix T(a)=[[L(a),1],[1,1/L(a)]]. Also L(a)^2(1-a^2)=1-x follows from W'^2-xW^2=1-x. Define h(a)=-1/(a V_t(a)) where V_t is the derivative in t.

By subtracting these three simple pole parts and bounding the analytic remainder on a larger circle, Cauchy's coefficient bound gives

    [t^n] H = sum_{a in {r,p,conj(p)}} h(a) T(a) a^{-n} + O(R^{-n})

entrywise for some R>rho below the next pole modulus. Locally in x we may use the same R and uniform constants by continuity of the poles and boundedness on a compact contour. A finite set of such neighborhoods covers any compact interval [a,b] inside (0,1).

Take determinants. The contribution from r alone vanishes by rank one. The mixed r,p term has coefficient

    K = h(r) h(p) (L(r)-L(p))^2 / (L(r)L(p)),

which is nonzero since L(r)^2 differs from L(p)^2. The conjugate gives the conjugate term. All remaining terms have size O(rho^{-2n}+(rR)^{-n}). Since [t^n]H is s^{-n} times the coefficient matrix in z, uniformly on [a,b] we have, for some eta<1,

    (r rho)^n s^{-2n} F_n = 2 |K| cos(n theta - arg K) + O(eta^n).

On that compact interval K is smooth with positive minimum modulus and admits a continuous smooth argument. The phase has positive derivative for large n since theta' has positive minimum there. At each successive integer multiple of pi attained by the phase, the sign therefore alternates. This forces at least n(theta(b)-theta(a))/pi - O(1) distinct sign reversals in the open interval. Sending a down to 0 and b up to 1 after taking a liminf proves the global lower bound 1/3, matching the degree bound. Applying the same lower bound to compact subintervals of (0,a) and (b,1), then using the total degree bound, proves the asserted local asymptotic. The number of roots in excess of one per sign change is o(n), which gives the simplicity claim. QED.

## Search and boundaries of the claim

The researcher chose the model, endpoint statistics and size tilt, derived the first-vertex recurrence, and supplied the proof. The Python search computed the coefficient polynomials exactly for 1 <= n <= 60, showing that the signed determinant has alternating coefficients and falsifying the initial hope of a fixed alternating correlation sign for every size bias. Already F_5 is a positive multiple of x^4(84x-25). A second exact search counted all distinct roots in (0,1) by real-root isolation through n=41. It suggested the sharper conjecture N_n=floor((n-2)/3). The theorem above proves the sharp limiting fraction and the limiting distribution, not that exact finite-n conjecture. No literature search preceded this proof.
