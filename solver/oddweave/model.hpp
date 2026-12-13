#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <iterator>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#if defined(_MSC_VER) && defined(_M_X64)
#include <intrin.h>
#endif

namespace market {

using std::abs;
using std::int64_t;
using std::vector;
using Row = vector<int>;
using Matrix = vector<Row>;
using Reals = vector<double>;
using RealMatrix = vector<Reals>;

// C++17 equivalents for the nonzero masks used by Gray codes and leaves.
// The generic population count does not assume the optional x86 POPCNT ISA.
inline int low_bit(std::uint64_t x) {
    if (!x)
        return 64;
#if defined(__GNUC__) || defined(__clang__)
    return __builtin_ctzll(x);
#elif defined(_MSC_VER) && defined(_M_X64)
    unsigned long pos = 0;
    _BitScanForward64(&pos, x);
    return int(pos);
#else
    int i = 0;
    while (!(x & 1)) {
        ++i;
        x >>= 1;
    }
    return i;
#endif
}

inline int bit_count(std::uint64_t x) {
    x -= (x >> 1) & 0x5555555555555555ULL;
    x = (x & 0x3333333333333333ULL) + ((x >> 2) & 0x3333333333333333ULL);
    x = (x + (x >> 4)) & 0x0f0f0f0f0f0f0f0fULL;
    return int((x * 0x0101010101010101ULL) >> 56);
}

inline void check(bool ok, const char *msg) {
    if (!ok)
        throw std::invalid_argument(msg);
}
inline void guard(bool ok, const char *msg) {
    if (!ok)
        throw std::overflow_error(msg);
}
inline int narrow(int64_t x) {
    guard(-100000000 <= x && x <= 100000000, "row entry");
    return int(x);
}
inline int rounded(double x) {
    guard(abs(x) < 100000000., "multiplier");
    return int(std::floor(x + .5));
}

// Reproducible integer-only permutations for both search branches.
// The state depends on stage counters only. No timing or external entropy.
struct Mixer {
    std::uint64_t state;
    explicit Mixer(std::uint64_t s) : state(s) {}
    std::uint64_t next() {
        std::uint64_t x = (state += 0x9e3779b97f4a7c15ULL);
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }
    int below(int n) { return int(next() % std::uint64_t(n)); }
    void permute(Row &v) {
        for (int i = int(v.size()); i > 1; --i)
            std::swap(v[i - 1], v[below(i)]);
    }
    Row order(int n) {
        Row v(n);
        std::iota(v.begin(), v.end(), 0);
        permute(v);
        return v;
    }
};

struct Problem {
    int m = 0, n = 0;
    Matrix a;
    Row b;

    static Problem read() {
        Problem p;
        check(bool(std::cin >> p.m >> p.n), "missing dimensions");
        check(p.m >= 1 && p.m <= 32 && p.n >= 1 && p.n <= 192, "dimensions");
        p.a.assign(p.m, Row(p.n));
        p.b.resize(p.m);
        for (int i = 0; i < p.m; ++i) {
            for (int &v : p.a[i]) {
                check(bool(std::cin >> v), "missing coefficient");
                check(v >= 0 && v <= 199, "coefficient");
            }
            check(bool(std::cin >> p.b[i]) && p.b[i] >= 0 && p.b[i] <= 199 * p.n, "target");
        }
        return p;
    }
    int64_t product(int i, const Row &x) const {
        int64_t sum = 0;
        for (int j = 0; j < n; ++j)
            sum += int64_t(a[i][j]) * x[j];
        return sum;
    }
    bool satisfies(const Row &x, bool homogeneous) const {
        for (int i = 0; i < m; ++i)
            if (product(i, x) != (homogeneous ? 0 : b[i]))
                return false;
        return true;
    }
    int64_t residual(const Row &x) const {
        check(int(x.size()) == n, "wrong witness dimension");
        for (int v : x)
            check(v == 0 || v == 1, "nonbinary witness");
        int64_t value = 0;
        for (int i = 0; i < m; ++i)
            value += abs(product(i, x) - b[i]);
        return value;
    }
};

struct Report {
    const Problem &p;
    int64_t best = std::numeric_limits<int64_t>::max();
    int attempts = 0, tours = 0, pivots = 0, failures = 0, decodes = 0;
    int64_t reduction_nodes = 0, decoding_nodes = 0, moves = 0;
    int64_t comparisons = 0;
    int refinements = 0, max_tail = 0, escapes = 0, fixed = 0;
    int frontiers = 0, long_tours = 0, graphs = 0;
    int64_t graph_nodes = 0;
    int64_t opening = -1, frontier_gain = 0, graph_gain = 0;
    int64_t nodes() const { return reduction_nodes + decoding_nodes; }

    bool solved() const { return best == 0; }
    bool submit(const Row &x) {
        // Sole stdout gate, always computed on the full, original problem.
        const int64_t value = p.residual(x);
        if (value < best) {
            best = value;
            std::string bits;
            bits.reserve(p.n);
            for (int v : x)
                bits += char('0' + v);
            std::cout << value << ' ' << bits << std::endl;
        }
        return solved();
    }
    bool pair(Row x, int predicted_twice) {
        const int64_t direct = p.residual(x);
        for (int &v : x)
            v ^= 1;
        const int64_t reverse = p.residual(x);
        check(2 * std::min(direct, reverse) == predicted_twice, "sign-score mismatch");
        if (direct <= reverse)
            for (int &v : x)
                v ^= 1;
        return submit(x);
    }
    void stats() const {
        std::cerr << "moves " << moves << " bases " << attempts << " tours " << tours
                  << " pivots " << pivots << " reduction " << reduction_nodes
                  << " decodes " << decodes << " search " << decoding_nodes
                  << " pairs " << comparisons << " tail " << max_tail
                  << " mixed " << escapes << " preassigned " << fixed << " widened " << refinements
                  << " skipped " << failures << " frontier " << frontiers
                  << " extended " << long_tours << " graphs " << graphs
                  << " graph_nodes " << graph_nodes << " opening " << opening
                  << " frontier_gain " << frontier_gain << " graph_gain " << graph_gain << '\n';
    }
};

inline Row ordering(int n, int index) {
    int stride = 1 + (index * 23) % n;
    while (std::gcd(stride, n) != 1)
        ++stride;
    Row perm(n);
    for (int j = 0; j < n; ++j)
        perm[j] = int((int64_t(stride) * j + int64_t(index) * 47) % n);
    return perm;
}

// For a fixed removed pair, fold all four negative cross terms into
// the costs of two added columns. The only interaction left inside the
// innermost loop is the positive dot product of the two added columns.
inline int balanced_exchange(const Matrix &gram, const Row &x, const Row &change,
                             int &f, int &g, int &h, int &w) {
    Row removed, added, adjusted(x.size());
    for (int i = 0; i < int(x.size()); ++i)
        (x[i] ? removed : added).push_back(i);
    int best = 0;
    for (int u = 1; u < int(removed.size()); ++u)
        for (int v = 0; v < u; ++v) {
            int i = removed[u], j = removed[v];
            int base = change[i] + change[j] + 2 * gram[i][j];
            for (int k : added)
                adjusted[k] = change[k] - 2 * (gram[i][k] + gram[j][k]);
            for (int a = 1; a < int(added.size()); ++a) {
                int k = added[a], subtotal = base + adjusted[k];
                for (int b = 0; b < a; ++b) {
                    int l = added[b];
                    int score = subtotal + adjusted[l] + 2 * gram[k][l];
                    if (score < best) {
                        best = score;
                        f = i;
                        g = j;
                        h = k;
                        w = l;
                    }
                }
            }
        }
    return best;
}

// A fast initial witness and an independent approximation path. Minimize
// squared residual by small sets of flips, reporting by L1 only.
inline void local(Report &out, int starts) {
    const Problem &p = out.p;
    int n = p.n;
    Matrix gram(n, Row(n));
    for (const auto &a : p.a)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k)
                gram[j][k] += a[j] * a[k];
    Row origin(p.m);
    for (int i = 0; i < p.m; ++i)
        origin[i] = std::accumulate(p.a[i].begin(), p.a[i].end(), -2 * p.b[i]);
    for (int pass = 0; pass < starts; ++pass) {
        Row x(n), r = origin;
        for (int j : ordering(n, pass)) {
            int64_t s = 0;
            for (int i = 0; i < p.m; ++i)
                s += int64_t(r[i]) * p.a[i][j];
            x[j] = s < 0 || (s == 0 && ((pass + j) & 1));
            for (int i = 0; i < p.m; ++i)
                r[i] += (2 * x[j] - 1) * p.a[i][j];
        }
        if (out.submit(x))
            return;
        Row change(n), sign(n);
        int balanced_left = starts >= 6 && pass < 2 ? 2 : 0;
        for (int iter = 0; iter < 32; ++iter) {
            // With the checked dimensions and entries, the absolute value
            // of any four-flip score is <= (8*n+16)*m*199^2 < 2^31.
            for (int j = 0; j < n; ++j) {
                int64_t grad = 0;
                for (int i = 0; i < p.m; ++i)
                    grad += int64_t(r[i]) * p.a[i][j];
                sign[j] = 1 - 2 * x[j];
                change[j] = int(gram[j][j] + sign[j] * grad);
            }
            int cost = 0, f = -1, g = -1, h = -1, w = -1;
            for (int i = 0; i < n; ++i) {
                if (change[i] < cost) {
                    cost = change[i];
                    f = i;
                    g = -1;
                }
                for (int j = 0; j < i; ++j) {
                    int v = change[i] + change[j] + 2 * sign[i] * sign[j] * gram[i][j];
                    if (v < cost) {
                        cost = v;
                        f = i;
                        g = j;
                    }
                }
            }
            if (cost == 0)
                for (int i = 2; i < n; ++i)
                    for (int j = 1; j < i; ++j) {
                        int base = change[i] + change[j] + 2 * sign[i] * sign[j] * gram[i][j];
                        for (int k = 0; k < j; ++k) {
                            int cross = sign[i] * gram[i][k] + sign[j] * gram[j][k];
                            int v = base + change[k] + 2 * sign[k] * cross;
                            if (v < cost) {
                                cost = v;
                                f = i;
                                g = j;
                                h = k;
                            }
                        }
                    }
            if (cost == 0 && balanced_left > 0) {
                --balanced_left;
                cost = balanced_exchange(gram, x, change, f, g, h, w);
            }
            if (cost == 0)
                break;
            ++out.moves;
            for (int j : {f, g, h, w})
                if (j >= 0) {
                    x[j] ^= 1;
                    for (int i = 0; i < p.m; ++i)
                        r[i] += 2 * sign[j] * p.a[i][j];
                }
            if (out.submit(x))
                return;
        }
    }
}

} // namespace market
