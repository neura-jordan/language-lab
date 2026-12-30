#include "challenge.hpp"
#include <cstdlib>
#include <iostream>
#include <limits>
#include <set>
#include <vector>

namespace {
void require(bool condition, int line) {
    if (!condition) {
        std::cerr << "Check failed on line " << line << '\n';
        std::exit(EXIT_FAILURE);
    }
}
#define CHECK(condition) require((condition), __LINE__)

// Independent angular description, evaluated without the rational expansion.
long double reference(long double x, long double r, int gain, int pos, int neg) {
    const long double k = std::sqrt(3.0L);
    const long double theta = 2 * std::atan(x / (k*r));
    const long double third = std::sin(3*theta) / k;
    return std::sin(theta) / k * (gain + std::max(pos*third, -neg*third));
}

// Return b^8 * P(a/b) in exact integer arithmetic for the small test endpoints.
std::int64_t homogeneous(const Poly& p, int a, int b) {
    std::int64_t y = p[8], power = 1;
    for (int i = 7; i >= 0; --i) {
        power *= b;
        y = y*a + power*p[i];
    }
    return y;
}

std::vector<int> inspect(int family, std::uint64_t seed, long double r,
                         int gain, int pos = 0, int neg = 0) {
    const Cert cert = C::make(family, seed);
    CHECK(cert.n == (family == 0 ? 1 : 6));
    CHECK(cert.at(0) == 0);
    CHECK(cert.s[cert.n-1].a == 3 && cert.s[cert.n-1].b == 1);
    const long double expected[] = {-3*r, -r, 0, r, 3*r, 3};
    auto check_sample = [&](double x, double y) {
        CHECK(std::isfinite(y) && std::abs(y) < 8);
        CHECK(x == 0 ? y == 0 : (x < 0 ? y < 0 : y > 0));
        CHECK(std::abs(reference(x, r, gain, pos, neg) - y) < 2e-12L);
    };
    std::vector<int> signature;
    int left_a = -3, left_b = 1;
    for (int i = 0; i < cert.n; ++i) {
        const Piece& part = cert.s[i];
        const int a = part.a, b = part.b;
        CHECK(b > 0 && b <= 64 && std::gcd(a,b) == 1);
        CHECK(a*left_b > left_a*b && a <= 3*b);
        if (family == 1)
            CHECK(std::abs(static_cast<long double>(a)/b - expected[i]) < 1e-15L);
        // The denominator is strictly positive everywhere by coefficient signs.
        CHECK(part.q[0] > 0);
        for (int k = 0; k <= 8; ++k) {
            CHECK(std::abs(part.p[k]) <= 20000 && std::abs(part.q[k]) <= 20000);
            CHECK(k % 2 ? part.q[k] == 0 : part.q[k] >= 0);
        }
        if (i > 0) {
            const Piece& prior = cert.s[i-1];
            CHECK(prior.q == part.q && prior.p != part.p);
            CHECK(homogeneous(prior.p, left_a, left_b) == homogeneous(part.p, left_a, left_b));
        }
        const double left = double(left_a)/left_b, right = double(a)/b;
        check_sample(left, part.at(left));
        check_sample(right, part.at(right));
        check_sample(right, cert.at(right));
        for (double x : {std::nextafter(left, right), std::nextafter(right, left)})
            check_sample(x, cert.at(x));
        signature.insert(signature.end(), {a,b});
        signature.insert(signature.end(), part.p.begin(), part.p.end());
        signature.insert(signature.end(), part.q.begin(), part.q.end());
        left_a = a;
        left_b = b;
    }
    double peak = 0;
    for (double x : {-1.0, -0.5, 0.5, 1.0})
        peak = std::max(peak, std::abs(cert.at(x)));
    CHECK(peak > 0.4 && peak < 80);
    for (int i = -384; i <= 384; ++i) {
        const double x = i/128.0;
        check_sample(x, cert.at(x));
    }
    return signature;
}
} // namespace

int main() {
    constexpr long double scales[] = {1.0L/3, 0.5L, 2.0L/3, 1, 1.5L};
    std::set<std::vector<int>> simple, transfer;
    for (int g = 3; g <= 8; ++g)
        for (long double r : scales) {
            const auto key = inspect(0, simple.size(), r, g);
            CHECK(simple.insert(key).second);
        }
    for (int rank = 0; rank < 7; ++rank)
        for (int pos = 2; pos <= 9; ++pos) {
            int seen = 0;
            for (int neg = 2; neg <= 9; ++neg) {
                if (pos == neg || seen++ != rank) continue;
                for (int g = 3; g <= 8; ++g)
                    for (int i = 0; i < 3; ++i) {
                        const auto key = inspect(1, transfer.size(), scales[i], g, pos, neg);
                        CHECK(transfer.insert(key).second);
                    }
            }
        }
    CHECK(simple.size() == 30 && transfer.size() == 1008);
    const auto high = std::numeric_limits<std::uint64_t>::max();
    for (int j : {0,1}) {
        const auto size = j == 0 ? simple.size() : transfer.size();
        for (auto seed : {high, high-1, high-2, high-3}) {
            const Cert a = C::make(j, seed), b = C::make(j, seed % size);
            CHECK(a.n == b.n);
            for (int i = 0; i < a.n; ++i) {
                CHECK(a.s[i].a == b.s[i].a && a.s[i].b == b.s[i].b);
                CHECK(a.s[i].p == b.s[i].p && a.s[i].q == b.s[i].q);
            }
        }
    }
    std::cout << "All checks passed.\n";
}
