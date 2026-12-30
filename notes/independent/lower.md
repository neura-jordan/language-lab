# The first reversals have three different inverse-cubic limits

This extension was developed after the initial literature check. Keep the notation of frozen.md. Let q be the residue of n+1 modulo 3 and u_{q,j} the jth strictly positive zero of

    g_q(u) = e^{-3u/2} + 2 cos(sqrt(3)u/2+2 pi q/3).

For each fixed j the jth-smallest sign reversal in (0,1) satisfies

    x = (125/(9 n^3)) (u_{q,j}^3 + O_j(1/n)).

In particular the first reversals are polynomially close to 0 and the last ones are exponentially close to 1.

## Proof

Write lambda=y^3/3, s=tanh(lambda), x=s^2 and y^2=5u/n. Let omega=exp(2 pi i/3). We work uniformly on each bounded complex u disk. For small nonzero y the three poles near 0 are the solutions of

    3(atanh(t)-t) = y^3.

Indeed a local analytic cube root of the left side is t(1+t^2/5+O(t^4)), with derivative 1 at 0. Inverting gives these three poles

    a_i = y omega^i (1-y^2 omega^{2i}/5+O(y^4)),    i=0,1,2.

No other poles enter a sufficiently small fixed circle |t|=R around zero. This also follows from Rouché applied to sV, which limits to sinh(t)-t cosh(t) with a triple zero at 0. On that circle H is O(|s|) entrywise. Thus the coefficient matrix equals the sum of the three pole contributions h(a_i)T(a_i)a_i^{-n} with a remainder O(|s|R^{-n}).

At a pole a the identity V_t(a)=-a^2 L(a)/s gives h(a)=s/(a^3 L(a)). Therefore h(a_i)=1/3+O(y^2) and L(a_i)=1+y^2 omega^{2i}/2+O(y^4). For distinct i,j with k the remaining index, the mixed determinant multiplier is

    h(a_i)h(a_j)(L(a_i)-L(a_j))^2/(L(a_i)L(a_j))
         = - y^4 omega^k/12 + O(y^6),

using (omega^{2i}-omega^{2j})^2=-3 omega^k. Also

    (y^2/(a_i a_j))^n =
        omega^{kn} exp(-u omega^{2k}) (1+O(1/n))

uniformly on the disk by the expansion of a_i. Consequently

    G_n(u) := -12 y^{2n-4} s^{-2n} F_n(s^2)
             = sum_{k=0}^2 omega^{k(n+1)} exp(-u omega^{2k}) + O(1/n)
             = e^{u/2} g_q(u) + O(1/n).

The contour remainder after normalization is negligible since its cross term is O(|y|^{n-1} R^{-n}) and |y|=O(n^{-1/2}). The expression G_n is single-valued and analytic in u near these disks, including 0. To see the behavior at zero explicitly, write d=n-floor((n-2)/3). The factor x^d of F_n proved in frozen.md shows that G_n has a zero of order at least 3d-2n-2=q in u, with order 0 meaning that no zero is forced. The sum on the right has exact order q since its power series filters out all powers other than those congruent to q modulo 3. Dividing the uniform expansion by u^q is valid on the full disk by the maximum modulus principle on its boundary.

The positive zeros of g_q are infinite by alternating cosine extrema and simple. A simultaneous zero of g_q and its derivative would require cosine and sine to equal -e^{-3u/2}/2 and -sqrt(3)e^{-3u/2}/2 respectively, impossible for u>0. On any fixed compact positive interval starting at zero, terminating away from a zero and containing at least the first j positive roots, uniform convergence after division rules out new roots away from small neighborhoods of those limiting roots. Rouché in each such neighborhood gives one simple zero, real by conjugation and within O_j(1/n) of its limit by simplicity. Since x=tanh^2(y^3/3) is increasing in real u>0 and equals (125/(9n^3))u^3(1+O(n^{-3})) there on bounded intervals, the claim follows. QED.
