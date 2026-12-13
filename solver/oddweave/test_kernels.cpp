// White-box regression tests. Only generated data, no benchmark files.
// Build this translation unit by itself, -I pointing to the solver directory.
#include "enumerate.hpp"
#include "frontier.hpp"
#include <sstream>

using namespace market;
namespace {
struct Capture {
    std::ostringstream text;
    std::streambuf* previous;
    Capture() : previous(std::cout.rdbuf(text.rdbuf())) {}
    ~Capture() { std::cout.rdbuf(previous); }
    void verify(const Problem& p, const Report& out) const {
        std::istringstream s(text.str());
        int64_t prev = std::numeric_limits<int64_t>::max();
        std::string bits;
        int64_t value = 0;
        while (s >> value >> bits) {
            Row x;
            for (char digit : bits) x.push_back(digit - '0');
            check(value < prev && value == p.residual(x), "printed witness");
            prev = value;
        }
        check(s.eof() && prev == out.best, "output stream");
    }
};

void check_profiles() {
    int active = 0;
    for (int r : {1, 2, 4, 5, 6, 21, 42, 43, 62, 63, 118, 119}) {
        Reals compact(r);
        for (int j = 0; j < r; ++j)
            compact[j] = std::exp(.038 * (r * .5 - j));
        for (double extra : {0., 1.e-32, 1.e32, std::numeric_limits<double>::quiet_NaN()}) {
            Reals padded(compact);
            padded.resize(r + 37, extra);
            for (int cells : {192, 512}) {
                auto a = Profile(compact, r, r * .26, cells).plan(97000.);
                auto b = Profile(padded, r, r * .26, cells).plan(97000.);
                check(a == b && int(b.size()) == r, "inactive suffix affected profile");
                for (int j = 0; j < r; ++j) {
                    check(b[j] >= 0. && b[j] <= r * .26 + 1.e-5, "invalid radius");
                    if (j) check(b[j] <= b[j-1], "nonmonotone profile");
                }
                active += int(a.back() < a.front());
            }
        }
    }
    check(active > 0, "no profile exercised");
}

struct MergeAccess final : SignMerge {
    static void test() {
        Mixer mix(0x10570611ULL);
        int sizes[5]{};
        for (int iter = 0; iter < 10000; ++iter) {
            Item a, b, q, qr;
            int norm1 = 0, norm2 = 0, diff1 = 0, diff2 = 0;
            for (int j = 0; j < 16; ++j) {
                int x = mix.below(10001) - 5000, y = mix.below(10001) - 5000;
                a.y[j] = std::int16_t(x);
                b.y[j] = std::int16_t(y);
                norm1 += abs(x + y);
                norm2 += (x + y) * (x + y);
                diff1 += abs(x - y);
                diff2 += (x - y) * (x - y);
                int s = mix.below(7) - 3, c = mix.below(2);
                q.y[j] = std::int16_t(s + c);
                qr.y[j] = std::int16_t(s - c);
            }
            check(norm1 == score<true>(a, b) && norm2 == score<false>(a, b)
                && diff1 == score<true, true>(a, b) && diff2 == score<false, true>(a, b),
                "score kernel");
            Row axes = mix.order(16);
            axes.resize(1 + mix.below(12));
            int got[4]{}, qonly[2]{}, other[2]{};
            int k = probes(q, &qr, axes, got);
            int u = probes(q, nullptr, axes, qonly);
            int v = probes(qr, nullptr, axes, other);
            check(k >= 2 && k <= 4 && u == 2 && v == 2, "probe count");
            ++sizes[k];
            Row expected{qonly[0], qonly[1], other[0], other[1]};
            std::sort(expected.begin(), expected.end());
            expected.erase(std::unique(expected.begin(), expected.end()), expected.end());
            std::sort(got, got + k);
            check(expected == Row(got, got + k), "missing or repeated orientation");
        }
        check(sizes[2] && sizes[3] && sizes[4], "untested probe cardinality");
        for (int n : {0, 5, 383, 384, 385, 16384, 196608}) {
            int a = 97, b = n + 97, c = a, d = b;
            limit_bucket(a, b, 123, 5);
            limit_bucket(c, d, 123, 5);
            check(a == c && b == d && b - a == std::min(384, n) &&
                  a >= 97 && b <= n + 97, "bounded bucket window");
        }
    }
};

void check_orientation() {
    bool direct = false, reverse = false, tie = false;
    Mixer g(799);
    Problem p{4, 10, Matrix(4, Row(10)), Row(4)};
    for (int i = 0; i < p.m; ++i) {
        for (int& a : p.a[i]) a = g.below(200);
        // Force precisely two odd row totals. With an odd number of
        // such totals the two orientations cannot tie.
        if ((std::accumulate(p.a[i].begin(), p.a[i].end(), 0) & 1) != int(i < 2))
            p.a[i][0] ^= 1;
        p.b[i] = std::accumulate(p.a[i].begin(), p.a[i].end(), 0) / 2;
    }
    Report report{p};
    Capture sink;
    for (int v = 0; v < (1 << p.n); ++v) {
        Row x(p.n), y(p.n);
        for (int i = 0; i < p.n; ++i) {
            x[i] = (v >> i) & 1;
            y[i] = 1 - x[i];
        }
        int a = int(p.residual(x)), b = int(p.residual(y));
        direct |= a < b; reverse |= b < a; tie |= a == b;
        report.pair(x, 2 * std::min(a, b));
    }
    check(direct && reverse && tie, "orientation coverage");
    sink.verify(p, report);
}

void check_frontiers() {
    Mixer g(1609);
    for (int n : {32, 35, 64, 90, 127, 140, 192}) {
        for (int groups : {4, 8}) {
            if (n < groups * 8) continue;
            for (int mode = 0; mode < 3; ++mode) {
                Problem p{16, n, Matrix(16, Row(n)), Row(16)};
                for (int i = 0; i < p.m; ++i) {
                    for (int& a : p.a[i]) a = mode == 0 ? g.below(200) : (mode == 1 ? 0 : 199);
                    p.b[i] = std::accumulate(p.a[i].begin(), p.a[i].end(), 0) / 2;
                }
                for (bool wide : {false, true}) {
                    Report out{p};
                    Capture sink;
                    Frontier(out, mode, 96, wide, 2000000).run(groups);
                    check(out.frontiers == 1 && out.comparisons > 0 &&
                          out.best < std::numeric_limits<int64_t>::max(), "empty frontier");
                    const auto pairs = out.comparisons;
                    Frontier(out, mode, 96, wide, pairs).run(groups);
                    check(out.comparisons == pairs && out.frontiers == 1, "pair cap");
                    sink.verify(p, out);
                }
            }
        }
    }
}
}

int main() {
    try {
        check_profiles();
        MergeAccess::test();
        check_orientation();
        check_frontiers();
        std::cout << "PASS profiles, norm kernels, probe union, orientation, frontiers\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
