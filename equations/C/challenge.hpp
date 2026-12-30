#pragma once
#include "../api.hpp"

namespace C {
inline Cert make(int j, std::uint64_t seed) {
    assert(j == 0 || j == 1);
    constexpr int numer[] = {1, 1, 2, 1, 3};
    constexpr int denom[] = {3, 2, 3, 1, 2};
    const int scales = j == 0 ? 5 : 3;
    int code = static_cast<int>(seed % (j == 0 ? 30u : 1008u));
    const int index = code % scales;
    code /= scales;
    const int gain = 3 + code % 6;
    code /= 6;

    // r = m/n. Write the scaled fundamental as u*x/(v + w*x^2).
    const int m = numer[index], n = denom[index];
    const int divisor = std::gcd(2*m*n, std::gcd(3*m*m, n*n));
    const int u = 2*m*n/divisor, v = 3*m*m/divisor, w = n*n/divisor;
    Cert cert;
    if (j == 0) {
        cert.add({0, gain*u}, {v, 0, w});
        return cert;
    }

    const int positive = 2 + code % 8;
    int negative = 2 + code / 8;
    if (negative >= positive) ++negative;

    // D = v + w*x^2. The common denominator is D^4.
    const Poly q{v*v*v*v, 0, 4*v*v*v*w, 0, 6*v*v*w*w, 0, 4*v*w*w*w, 0, w*w*w*w};
    auto branch = [=](int slope) {
        // P = gain*u*x*D^3 + 3*slope*u^2*x^2*(D^2 - 4*u^2*x^2).
        const int a = gain*u, b = 3*slope*u*u;
        return Poly{0, a*v*v*v, b*v*v, 3*a*v*v*w, b*(2*v*w-4*u*u),
                    3*a*v*w*w, b*w*w, a*w*w*w};
    };
    const Poly below = branch(-negative), above = branch(positive);
    constexpr int knots[] = {-3, -1, 0, 1, 3};
    for (int i = 0; i < 5; ++i) {
        const int a = knots[i]*m, g = std::gcd(a, n);
        cert.add(i % 2 == 0 ? below : above, q, a/g, n/g);
    }
    cert.add(above, q);
    return cert;
}
} // namespace C
