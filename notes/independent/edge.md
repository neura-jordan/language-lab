# The last few reversals have exponential spacing

This is an extension of frozen.md, developed after the initial literature check. Keep its notation. Let x_{n,j} be the jth-largest sign change in (0,1), with j fixed and n sufficiently large. Then

    1-x_{n,j} = 4 (j/(j+1))^n (1 + (8j+4)/n + O_j(n^{-2})).

In particular the last reversal lies only about 4 times 2^(-n) below unity. The proof below also isolates each of these roots as a simple real zero.

## Proof

Use a=(1-s)/(1+s), so x=((1-a)/(1+a))^2. Write M_n(a)=[t^n]H, where H is the symmetric matrix in the original proof, and f_n(a)=det M_n(a)=s^{-2n}F_n(x). Define

    Q = e^{-2t}(1+t)/(1-t).

The upper-left, off-diagonal and lower-right entries of H are respectively

    (1-a)(1+a e^{-2t}) / ((1+a)(1-t)(1-aQ)),
    (1-a)e^{-t} / ((1-t)(1-aQ)),
    (1-a)(1+Q) / (2(1-aQ)).

Near a=0 there is a unique analytic simple pole r(a) near 1 by the implicit function theorem applied to 1-t-a e^{-2t}(1+t). The coefficient contribution from this pole is P_n(a)=h(r)T(r)r^{-n}, as in frozen.md. It is analytic in a near 0 and has rank one, including at 0 by continuity. Put J_n=M_n-P_n. For fixed m, [a^m]P_n is O_m(n^m) entrywise by differentiating r^{-n}. At a=0 its upper-left entry equals 1.

We first show that for each fixed integer m>=0,

    [a^m] f_n(a) =
        (-1)^{n+m+1} (2m+2)^n / (2 n!)
        * (1-4(m+1)^2/n+O_m(n^{-2})).                 (1)

For any fixed R>1 and a sufficiently small, each entry of J_n is the contour integral of the corresponding entry of H times t^{-n-1} around |t|=R divided by 2 pi i. Indeed the contour includes 0 and the pole r(a), whose residue is exactly -P_n in this integral. It includes no other poles, by Rouché's theorem on 1-t-a e^{-2t}(1+t). Thus [a^m]J_n is the same integral with [a^m]H in place of H. This remains true for any chosen R>1 since the analytic neighborhood in a may shrink with R.

Each entry of [a^m]H is a finite sum of e^{-ct} times rational functions of t having poles only at 1 and bounded at infinity. In the three entries the largest possible c is respectively 2m, 2m+1, and 2m+2. For c>0, an individual integral is O_m(sqrt(n)c^n/n!) using radius n/c and Stirling's formula. For c=0 it vanishes for n>0 by taking R to infinity. The unique highest exponential, in the lower-right entry, is Q^{m+1}/2. Write k=m+1. At infinity its rational factor has the expansion

    ((1+t)/(1-t))^k / 2 =
       ((-1)^k/2) (1+2k/t+2k^2/t^2+O_k(t^{-3})).

Termwise Laurent integration against e^{-2kt} t^{-n-1} gives the leading coefficient (-1)^k(-2k)^n/(2n!), multiplied by

    1 - 4k^2/(n+1) + 8k^4/((n+1)(n+2)) + O_k(n^{-5/2}),

where the remainder bound uses the same radius n/(2k). Since det P_n=0 identically, [a^m]det(P_n+J_n) is dominated by precisely this term multiplied by the upper-left entry of P_n(0), which is 1. Every other mixed term has lower exponential base times at most a polynomial in n. Products of two entries of J_n have an extra factorial in the denominator and are negligible. This proves (1).

To use (1) on exponentially small scales, one needs a tail bound. Fix j>=1, put kappa=log((j+1)/j), and take constants 0<2b<alpha<kappa. For |a|<=e^{-alpha n} we have |aQ|=o(1) on |t|=bn. On this circle the same Rouché argument shows that r(a) is the only enclosed pole of H, and the displayed formulas bound the entries there by O(e^{2bn}). Thus J_n=O(e^{2bn}(bn)^{-n}). Since r(a)=1+O(a) and P_n is uniformly bounded on this disk, rank-one cancellation gives

    sup_{|a|<=e^{-alpha n}} |f_n(a)| = O(e^{2bn}(bn)^{-n}).

Cauchy's estimates now imply that, on |a|<=C e^{-kappa n} for any fixed C>0, the Taylor tail starting at degree L is

    O_{C,L}( e^{2bn}(bn)^{-n} exp(-(kappa-alpha)n L) ).

By choosing the fixed integer L large enough, this is exponentially smaller than
(2j)^n e^{-kappa n(j-1)}/(2 n!), by Stirling's formula.

Substitute a=e^{-kappa n}z and divide by (-1)^{n+j}(2j)^n e^{-kappa n(j-1)}/(2 n!). In the finite sum the bases (m+1)e^{-kappa m} have an equal maximum only at m=j-1,j, as follows by taking successive ratios. Uniformly on each fixed disk the normalized function is

    z^{j-1} (1-4j^2/n+O_j(n^{-2}))
       -z^j (1-4(j+1)^2/n+O_j(n^{-2})) + O_C(delta^n)

for some delta<1. Applying Rouché's theorem about the limit z^{j-1}(1-z) on |z|=2 gives exactly j zeros counted with multiplicity. On |z-1|=1/4 it gives exactly one, which is real and simple by conjugation. This root equals 1+(8j+4)/n+O_j(n^{-2}). The corresponding roots for indices 1 through j-1, obtained by the same argument, have exponentially smaller a and account for all other zeros in the disk. Finally 1-x=4a/(1+a)^2 gives the formula. QED.
