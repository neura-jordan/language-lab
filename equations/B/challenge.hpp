#pragma once
#include "../api.hpp"
#include <random>

namespace B {

namespace detail {

inline void append(Cert& result, Poly p, Poly q, int right, int denominator) {
    int common = 0;
    for (int v : p) common = std::gcd(common, v);
    for (int v : q) common = std::gcd(common, v);
    for (int& v : p) v /= common;
    for (int& v : q) v /= common;
    result.add(p, q, right, denominator);
}

} // namespace detail

inline Cert make(int j, std::uint64_t seed) {
    assert(j == 0 || j == 1);
    std::mt19937_64 gen(seed);
    const int index = static_cast<int>(gen() % (j == 0 ? 30u : 180u));
    const int length = 1 + index % 5;
    constexpr int slopes[][2] = {{1,3}, {1,2}, {2,3}, {1,1}, {3,2}, {2,1}};
    const int b = slopes[index / 5 % 6][0];
    const int c = slopes[index / 5 % 6][1];
    const int bb = b*b, cc = c*c, scale = 2*length*b*c;

    Cert out;
    if (j == 0) {
        detail::append(out, {0, scale}, {cc, 0, bb}, 3, 1);
        return out;
    }

    constexpr int stops[][2] = {{1,1}, {3,2}, {2,1}};
    const int n = stops[index / 30 % 3][0];
    const int d = stops[index / 30 % 3][1];
    const int r = 1 + index / 90;
    const int k = (r-1)*d;
    const int t = cc*r*d;

    // Beyond a stop m/d the second pivot follows at 1/r of the input rate.
    auto outside = [&](int m, int right, int denominator) {
        // Numerator = scale (m + kx) (t + b^2 x (dx - m)).
        const Poly p = {scale*m*t, scale*(k*t - bb*m*m),
                        scale*bb*m*(d - k), scale*k*bb*d};
        // Denominator = (c^2 + b^2 x^2) ((crd)^2 + b^2 (dx - m)^2).
        const int u = t*r*d + bb*m*m;
        const int v = -2*bb*d*m;
        const int w = bb*d*d;
        const Poly q = {cc*u, cc*v, cc*w + bb*u, bb*v, bb*w};
        detail::append(out, p, q, right, denominator);
    };
    outside(-n, -n, d);
    detail::append(out, {0, scale}, {cc, 0, bb}, n, d);
    outside(n, 3, 1);
    return out;
}

} // namespace B
