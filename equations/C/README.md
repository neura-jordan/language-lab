# World C

Both families use a scaled sine in the tangent half-angle coordinate. For scale
$r>0$, let

$$
\theta=2\arctan\!\left(\frac{x}{\sqrt{3}\,r}\right),\qquad
s=\frac{\sin\theta}{\sqrt{3}}=\frac{2rx}{3r^2+x^2}.
$$

## Family 0

The law is $H(x)=g s$. This smooth, odd response reaches its positive maximum
at $x=\sqrt{3}\,r$. The positive inputs $x$ and $3r^2/x$ give the same reading
whenever both are in the domain.

The five scales are $1/3,1/2,2/3,1,3/2$. The integer gain ranges from 3 to 8.
These give 30 distinct curves. The location and height of the maximum identify
both parameters.

## Family 1

The gain now depends on a third harmonic. Each half of its cycle has its own
weight. Write $[z]_+=\max(z,0)$. The law is

$$
t=\frac{\sin(3\theta)}{\sqrt{3}}=3s(1-4s^2),\qquad
H(x)=s\left(g+p[t]_++n[-t]_+\right).
$$

The scale uses the first three choices above and the gain has the same range.
Choose distinct ordered weights $p,n$ from the integers 2 through 9. The result
is continuous and asymmetric. All four nonzero cusps fall strictly inside the
domain. The central switch is smoother because $s$ also vanishes there.

The identity

$$
t=\frac{6rx(r^2-x^2)(9r^2-x^2)}{(3r^2+x^2)^3}
$$

places the switches at $-3r,-r,0,r,3r$. The sign starts negative on the left
and alternates. The six pieces therefore need just two rational expressions.
With $s=ux/D$, $D=v+wx^2$ in reduced integer form, their common denominator
is $D^4$. The numerator for slope $k$ is

$$
guxD^3 + 3ku^2x^2(D^2-4u^2x^2),
$$

where $k=p$ on positive half-cycles and $k=-n$ on negative ones. The cusp
locations identify $r$, the reading at $r$ is $g/2$, and one interior
measurement from each sign determines the weights. There are
$3\cdot6\cdot8\cdot7=1008$ distinct curves.

## Coverage and limits

The seed indexes these finite grids cyclically with scale varying fastest, then
gain, then positive weight, then the rank of the remaining negative weight.
The two periods are 30 and 1008. Sequential seeds have correlated parameters.
Both families preserve the same reciprocal symmetry. Neither tests a general
unknown displacement of the origin. Measurements restricted to one sign of
the harmonic cannot identify the other weight.

All denominators are strictly positive on the real line. The largest absolute
power coefficient across both grids is 17280. Both laws have the sign of $x$
away from zero. Since $|s|,|t|\le 1/\sqrt{3}$, the magnitude is at most
$8/\sqrt{3}+3<8$. At $x=1$ it is at least $36/31$.

## Reproduction

Run this command in the component directory.

```sh
c++ -std=c++17 -O2 -Wall -Wextra -pedantic check.cpp -o check && ./check
```

The checker visits every parameter combination. It compares certificate
values against the trigonometric definitions at 769 grid points, every
endpoint and adjacent floating-point points. It verifies joins by exact
integer arithmetic, checks positivity of denominators by coefficient signs,
and checks coefficient bounds, endpoint ordering, distinct certificates and
wraparound near the largest 64-bit seed.
