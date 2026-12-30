#include "challenge.hpp"
#include <iostream>
#include <set>

namespace {
using Params = A::detail::Parameters;

// Reference law evaluated as shifted samples in physical x units.
long double reference(int j, Params params, long double x) {
    auto response = [params](long double y) {
        return y / (params.width / 2.0L + std::abs(y));
    };
    if (j == 0) return params.gain * response(x);
    const long double h = params.offset / 2.0L;
    return params.gain * (2*response(x) - response(x+h) - response(x-h));
}

void compare(long double actual, long double expected) {
    assert(std::isfinite(actual));
    assert(std::abs(actual - expected) < 1e-12L * (1 + std::abs(expected)));
}

// Exact integer value of b^3 F(a/b) for degree <= 3.
long long scaled(const Poly& f, int a, int b) {
    return 1LL*f[0]*b*b*b + 1LL*f[1]*a*b*b + 1LL*f[2]*a*a*b + 1LL*f[3]*a*a*a;
}

void check(int j, Params params, const Cert& c) {
    assert(c.n == (j ? 4 : 2));
    assert(c.at(0) == 0);
    int a = -3, b = 1;
    for (int i = 0; i < c.n; ++i) {
        const Piece& part = c.s[i];
        assert(part.b > 0 && part.b <= 64 && std::gcd(part.a, part.b) == 1);
        assert(a*part.b < b*part.a && part.a <= 3*part.b);
        for (int k = 0; k <= 8; ++k) {
            assert(std::abs(part.p[k]) <= 20000 && std::abs(part.q[k]) <= 20000);
            if (k > (j ? 3 : 1)) assert(!part.p[k] && !part.q[k]);
        }
        const double left = double(a)/b, right = double(part.a)/part.b;
        if (i > 0) {
            const Piece& prev = c.s[i-1];
            assert(scaled(prev.p,a,b)*scaled(part.q,a,b)
                == scaled(part.p,a,b)*scaled(prev.q,a,b));
        }
        assert(scaled(part.q,a,b) > 0 && scaled(part.q,part.a,part.b) > 0);
        for (double x : {left, std::nextafter(left, right), std::nextafter(right, left), right}) {
            compare(part.at(x), reference(j,params,x));
            compare(c.at(x), reference(j,params,x));
        }
        a = part.a;
        b = part.b;
    }
    assert(a == 3 && b == 1);
    const double probe = std::max(std::abs(c.at(1)), std::abs(c.at(0.5)));
    assert(probe > 0.4 && probe < 80);
    for (int m = -3072; m <= 3072; ++m) {
        const double x = m / 1024.0, y = c.at(x);
        compare(y, reference(j,params,x));
        assert(std::abs(y) < 18);
        if (m) assert(y*x*params.gain > 0);
    }
}
} // namespace

int main() {
    for (int j : {0, 1}) {
        const int count = j ? 168 : 56;
        std::set<std::array<int,3>> seen;
        for (int seed = 0; seed < count; ++seed) {
            const auto params = A::detail::draw(j, seed);
            assert(3 <= std::abs(params.gain) && std::abs(params.gain) <= 9);
            assert(1 <= params.width && params.width <= 4);
            assert(j ? (2 <= params.offset && params.offset <= 4) : params.offset == 0);
            seen.insert({params.gain, params.width, params.offset});
            check(j, params, A::make(j, seed));
        }
        assert(static_cast<int>(seen.size()) == count);
        const std::uint64_t large = ~std::uint64_t(0);
        check(j, A::detail::draw(j, large), A::make(j, large));
    }
    std::cout << "All checks passed.\n";
}
