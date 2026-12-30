#include "challenge.hpp"
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>

namespace {
using Wide = std::int64_t;

void require(bool ok, const char* why) {
    if (!ok) throw std::runtime_error(why);
}

struct Model {
    int length, b, c, n, d, r;

    // Independent geometric evaluation in angle coordinates.
    long double height(long double x) const {
        const long double gain = static_cast<long double>(b)/c;
        const long double y = std::copysign(
            std::max(0.0L, std::abs(x) - static_cast<long double>(n)/d), x);
        return length * std::sin(2*(std::atan(gain*x) - std::atan(gain*y/r)));
    }
};

Model decode(int j, int id) {
    const int lengths[] = {1, 2, 3, 4, 5};
    const int num[] = {1, 1, 2, 1, 3, 2};
    const int den[] = {3, 2, 3, 1, 2, 1};
    const int slope = id % 30 / 5;
    const int stop = j ? 2 + (id % 90)/30 : 6;
    const int g = std::gcd(stop, 2);
    return {lengths[id % 5], num[slope], den[slope], stop/g, 2/g,
            id < 90 ? 1 : 2};
}

Wide eval(const Poly& v, int x) {
    Wide ans = 0;
    for (int i = 8; i >= 0; --i) ans = ans*x + v[i];
    return ans;
}

// Derive both polynomials from two unit vectors. At 9 distinct points,
// equality up to a fixed positive scalar is exact through degree 8.
void identity(const Piece& piece, const Model& model, int side) {
    const auto [length, b, c, n, d, r] = model;
    const Wide h = side == 0 ? 1 : c*r*d;
    const Wide constant = Wide(c)*c*(h*h + Wide(b)*b*side*side*n*n);
    require(piece.q[0] > 0, "nonpositive scale");
    for (int x = -4; x <= 4; ++x) {
        const Wide a = b*x;
        const Wide z = side == 0 ? 0 : b*(d*x - side*n);
        const Wide sine = 2*a*c*(h*h - z*z) - 2*z*h*(c*c - a*a);
        const Wide modulus = (a*a + c*c)*(z*z + h*h);
        require(eval(piece.p, x)*constant == length*sine*piece.q[0],
                "numerator identity");
        require(eval(piece.q, x)*constant == modulus*piece.q[0],
                "denominator identity");
    }
}

void verify(const Cert& cert, int j, int id, std::set<std::vector<Wide>>& signatures) {
    const Model model = decode(j, id);
    require(cert.n == (j == 0 ? 1 : 3), "piece count");
    double left = -3;
    for (int i = 0; i < cert.n; ++i) {
        const Piece& s = cert.s[i];
        require(s.b > 0 && s.b <= 64 && std::gcd(s.a, s.b) == 1, "fraction");
        const double right = static_cast<double>(s.a)/s.b;
        require(right > left && right <= 3, "endpoint order");
        if (i < cert.n - 1)
            require(s.a == (2*i-1)*model.n && s.b == model.d, "stop");
        int common = 0;
        for (const auto& v : {s.p, s.q}) {
            for (int a : v) {
                require(std::abs(a) <= 20000, "coefficient bound");
                common = std::gcd(common, a);
            }
        }
        require(common == 1, "common integer factor");
        identity(s, model, j ? i-1 : 0);
        for (double e : {left, right}) {
            require(std::abs(s.at(e) - model.height(e)) < 1e-12L, "endpoint");
            require(std::abs(s.at(e) - cert.at(e)) < 1e-12, "join");
        }
        left = right;
    }
    require(left == 3 && cert.at(0) == 0, "coverage and origin");
    double probe = std::max(std::abs(cert.at(1)), std::abs(cert.at(.5)));
    require(probe > .4 && probe < 80, "probe size");
    std::vector<Wide> signature;
    for (int i = -3072; i <= 3072; ++i) {
        const double x = i/1024.0;
        const double y = cert.at(x);
        require(std::abs(y - model.height(x)) < 1e-12L, "angle formula");
        require(i == 0 || x*y > 0, "unexpected zero or sign");
        require(std::abs(y) <= model.length + 1e-12, "length");
        if (i % 128 == 0) signature.push_back(std::llround(y*1e8));
    }
    require(signatures.insert(signature).second, "repeated law");
}
} // namespace

int main() {
    std::set<std::vector<Wide>> signatures;
    for (int j = 0; j < 2; ++j) {
        const int count = j == 0 ? 30 : 180;
        std::set<int> seen;
        for (std::uint64_t seed = 0; seed < 16384 && int(seen.size()) < count; ++seed) {
            std::mt19937_64 rng(seed);
            int id = static_cast<int>(rng() % count);
            if (seen.insert(id).second) verify(B::make(j, seed), j, id, signatures);
        }
        require(int(seen.size()) == count, "incomplete coverage");
    }
    std::cout << "OK\n";
}
