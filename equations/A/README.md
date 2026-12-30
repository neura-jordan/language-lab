# A | A soft limiter and its change in slope

Let $R_d(v)=v/(d+|v|)$. The physical input is $x$ and the rescaled input is $v=2x$. Both families use signed integer gains $g$ with $3\le |g|\le 9$ and integer widths $d\in\{1,2,3,4\}$.

## Family 0

$$H(x)=gR_d(2x).$$

This monotone law compresses large amplitudes. The two branches have a common linear numerator and denominators $d\pm2x$. Each denominator is at least $d$ on its branch. The central slope and the value at 1 distinguish the 56 choices.

## Family 1

For $t\in\{2,3,4\}$, take the difference of the rises on adjacent intervals of equal width.

$$H(x)=g\big[2R_d(v)-R_d(v-t)-R_d(v+t)\big].$$

This measures a change in slope. The signal vanishes at zero, grows in magnitude, then falls back toward zero as the limiter saturates. The same reciprocal identity that simplifies the first law, $R_d(u)=1-d/(d+u)$ for $u\ge0$, cancels the leading terms of the second difference.

For $s=\operatorname{sign}(x)$ and $u=2|x|$, the two expressions for $H/(sg)$ are

$$
\begin{cases}
\dfrac{2u(2dt+t^2-du-u^2)}{(d+u)((d+t)^2-u^2)}, & 0\le u\le t,\\[5pt]
\dfrac{2dt^2}{(d+u)((d+u)^2-t^2)}, & t\le u\le6.
\end{cases}
$$

At zero use the continuous value 0. The outer numerators are constant. On both branches the denominator is at least $d^2(d+2t)$ since every factor in its linear factorization is positive and at least one is at least $d+2t$ on the outer branch. On the inner branch the difference of squares is at least $(d+t)^2-t^2$. The formulas agree at $u=t$. The inner numerator is positive for $u>0$ since the parenthesis is at least $dt$. The slopes agree at all joins because the original limiter has a continuous first derivative.

Each of the 168 parameter triples gives a distinct law. The nonzero jumps in the second derivative locate $\pm t/2$. On the common positive tail the monic cubic denominator in $u$ has quadratic coefficient $3d$. Once $d,t$ are fixed, the numerator determines $g$.

## Coverage and limitations

The first 56 or 168 seed values cover the respective Cartesian product exactly once, since 13 is coprime to both counts. Subsequent seeds may repeat. All coefficients have magnitude at most 1728. At $x=1$ the first family has magnitude at least 1. For the second family, increasing $t$ cannot decrease the magnitude at 1 because $R_d'$ decreases with absolute argument. At $t=2$ the magnitude there equals $8|g|/((d+2)(d+4))\ge 1/2$. Over the whole domain both magnitudes stay below 18, using oddness and the positivity of $R_d(u+t)+R_d(u-t)$ for $u>0$.

Both families are odd and share a fixed input scale. The second requires identifying smooth joins whose curvature changes abruptly. Outer intervals can be as short as one unit, so tail fitting under noise may be harder than recovering the overall shape. The design does not test asymmetric responses or arbitrary breakpoint placement.

Compile and run the checks with `g++ -std=c++17 -O2 check.cpp -o check && ./check`. They compare all parameter choices to direct shifted samples, including both expressions at every shared endpoint and nearby floating-point inputs. Integer cross-products verify exact agreement at the joins. The denominator bounds above cover the continuous intervals between test points.
