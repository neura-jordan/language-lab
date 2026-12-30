# B. Relative height of two rotating arms

For a unit arm whose angle is twice the angle of a guide of slope u, the
endpoint is

    R(u) = ((1 - u²)/(1 + u²), 2u/(1 + u²)).

An arm of length L has height L times the second coordinate. Measuring that
height relative to a second rotating arm with guide slope v gives the signed
area of the two vectors, scaled by L.

    H(x) = L det(R(v), R(u))
         = L sin(2 atan(u) - 2 atan(v))
         = 2L (u - v)(1 + uv) / ((1 + u²)(1 + v²)).

The common guide input is u = bx/c. The five lengths are 1 through 5 and the
six gains b/c are 1/3, 1/2, 2/3, 1, 3/2 and 2.

## Family 0

The reference arm is fixed at v = 0. This yields the single rational function
2Lbcx/(c² + b²x²). There are 30 choices.

## Family 1

The reference arm starts moving once the input passes a stop at distance
h = n/d in either direction. Its guide travels at a fraction 1/r of the
first guide's rate.

    v = (b/c) sign(x) max(0, |x| - h) / r.

The three stops are 1, 3/2 and 2. The two rate divisors are 1 and 2. This
gives 180 choices. The central interval uses family 0. On each outer
interval let m be the signed stop numerator, negative on the left. The
polynomials before removing any common integer factor are

    P = 2Lbc (m + (r - 1)dx) (c²rd + b²x(dx - m))
    Q = (c² + b²x²) ((crd)² + b²(dx - m)²).

The outer denominator is quartic. The numerator is quadratic for r = 1 and
cubic for r = 2. The additional motion can reverse the direction in which
the height changes.

## Bounds and coverage

All denominators are products of strictly positive sums of squares. At a
stop the second slope is exactly zero, so the pieces agree. The response is
odd, has the sign of x away from zero because |v| < |u| and uv ≥ 0, and is
bounded by L ≤ 5. At x = 1 the smallest height is 3/5. With b,c ≤ 3,
|m| ≤ 3, r,d ≤ 2 and L ≤ 5, the triangle inequality on the expanded
coefficients bounds |P_i| by 13770 and |Q_i| by 2349 before normalization.

The first output of the standard C++17 mt19937_64 engine seeded with the
supplied integer selects the index modulo 30 or 180. Length varies fastest,
followed by gain, stop and rate divisor. Repeats across seeds are expected.

Compile check.cpp with a C++17 compiler and run it without arguments.
It covers every index, checks endpoint values from both adjoining pieces,
and compares 6145 inputs per law with the trigonometric formula. An exact
integer check reconstructs the two vector coordinates independently and
tests each polynomial up to a common positive scale at nine points. This
proves polynomial equality through degree eight. Sampled signatures also
distinguish all 210 laws.

## Limitations

All laws have odd symmetry. Inputs confined between the stops cannot
identify the reference motion. If the first arm is vertical at a stop,
both one-sided first derivatives there vanish, making that stop harder to
detect in noisy data. The checks cover the scalar law only. They establish
neither recovery from noisy observations nor identifiability in the outer
context.
