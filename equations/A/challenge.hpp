#pragma once
#include "../api.hpp"

namespace A {
namespace detail {

struct Parameters {
    int gain, width, offset;
};

inline Parameters draw(int j, std::uint64_t seed) {
    assert(j == 0 || j == 1);
    const int count = j == 0 ? 56 : 168;
    // The first count indices form a permutation. Mix in higher digits too.
    int index = static_cast<int>((13 * (seed % count) + 17 * ((seed / count) % count)) % count);
    const int gain = (index % 2 == 0 ? 1 : -1) * (3 + (index / 2) % 7);
    const int width = 1 + (index / 14) % 4;
    const int offset = j == 0 ? 0 : 2 + index / 56;
    return {gain, width, offset};
}

} // namespace detail

inline Cert make(int j, std::uint64_t seed) {
    const auto [g, d, t] = detail::draw(j, seed);
    Cert c;
    if (j == 0) {
        c.add({0, 2*g}, {d, -2}, 0, 1);
        c.add({0, 2*g}, {d,  2});
        return c;
    }

    const int divisor = std::gcd(t, 2);
    const int a = t / divisor, b = 2 / divisor;
    const int k = (d + t) * (d + t);
    // Substitute u = 2*s*x on the half-axis with sign s.
    const auto inner = [&](int s, int end, int den) {
        c.add({0, 4*g*t*(2*d+t), -8*s*g*d, -16*g},
              {d*k, 2*s*k, -4*d, -8*s}, end, den);
    };
    const auto outer = [&](int s, int end, int den) {
        c.add({2*s*g*d*t*t},
              {d*(d*d-t*t), 2*s*(3*d*d-t*t), 12*d, 8*s}, end, den);
    };
    outer(-1, -a, b);
    inner(-1, 0, 1);
    inner( 1, a, b);
    outer( 1, 3, 1);
    return c;
}

} // namespace A
