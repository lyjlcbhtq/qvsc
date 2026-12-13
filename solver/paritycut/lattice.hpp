#pragma once
#include "common.hpp"

namespace pc {
namespace dense {

using V = vector<double>;
using M = vector<V>;
using Z = vector<Spins>;
using std::abs;

// Only the off-diagonal weights are supplied. The Gram diagonal is the
// negative least eigenvalue of W, an integer. Test half-shifts rather than
// factorizing the singular matrix at the boundary.
inline bool positive(const Z &w, double t) {
    int n = int(w.size());
    M l(n, V(n));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j <= i; ++j) {
            double a = i == j ? t : w[i][j];
            for (int k = 0; k < j; ++k)
                a -= l[i][k] * l[j][k];
            if (i == j) {
                if (!(a > 0.))
                    return false;
                l[i][i] = std::sqrt(a);
            } else
                l[i][j] = a / l[j][j];
        }
    return true;
}

inline Z gram(const Graph &graph) {
    const int n = graph.n;
    expect(n <= 512, "dense limit");
    Z g(n, Spins(n));
    for (auto [i, j, c] : graph.edges)
        g[i][j] = g[j][i] = c;
    int a = 0, b = 0;
    for (auto &row : g) {
        int total = 0;
        for (int c : row)
            total += abs(c);
        b = std::max(b, total);
    }
    while (a < b) {
        int p = (a + b) / 2;
        if (positive(g, double(p) + 0.5))
            b = p;
        else
            a = p + 1;
    }
    expect(a > 0 && a <= n, "unexpected diagonal");
    for (int i = 0; i < n; ++i)
        g[i][i] = a;
    return g;
}

inline bool kernel(const Z &G, const Spins &x) {
    for (auto &row : G) {
        int64_t a = 0;
        for (int j = 0; j < int(x.size()); ++j)
            a += int64_t(row[j]) * x[j];
        if (a)
            return false;
    }
    return true;
}
inline int narrow(int64_t x) {
    if (x > 1000000000LL || x < -1000000000LL)
        throw std::overflow_error("lattice entry");
    return int(x);
}
inline int nearest(double x) {
    if (!(abs(x) < 1000000000.0))
        throw std::overflow_error("lattice multiplier");
    return int(std::floor(x + 0.5));
}

struct Basis {
    Z vectors;
    int rank, columns;
    M mu;
    V d;
    int64_t swaps = 0, additions = 0;
    explicit Basis(Z v)
        : vectors(std::move(v)), rank(int(vectors.size())), columns(int(vectors.at(0).size())),
          mu(rank, V(rank)), d(rank) {
        rebuild();
    }

    // Modified Gram-Schmidt, also used to refresh after block tours.
    void rebuild() {
        M u(rank, V(columns));
        for (int i = 0; i < rank; ++i) {
            V &a = u[i];
            for (int q = 0; q < columns; ++q)
                a[q] = double(vectors[i][q]);
            for (int j = 0; j < i; ++j) {
                const V &b = u[j];
                double c = 0.;
                for (int q = 0; q < columns; ++q)
                    c += a[q] * b[q];
                c /= d[j];
                mu[i][j] = c;
                for (int q = 0; q < columns; ++q)
                    a[q] -= c * b[q];
            }
            double s = 0.;
            for (double x : a)
                s += x * x;
            if (!(std::isfinite(s) && s > 1e-16))
                throw std::overflow_error("singular basis");
            d[i] = s;
        }
    }
    // b_i <- b_i + c b_j, j < i. Gram-Schmidt lengths do not change.
    void axpy(int i, int j, int c) {
        if (!c)
            return;
        ++additions;
        expect(j < i, "row operation");
        for (int k = 0; k < columns; ++k)
            vectors[i][k] = narrow(vectors[i][k] + int64_t(c) * vectors[j][k]);
        for (int k = 0; k < j; ++k)
            mu[i][k] += c * mu[j][k];
        mu[i][j] += c;
    }
    void exchange(int i) {
        const int j = i - 1;
        double t = mu[i][j], a = d[j], b = d[i], w = b + a * t * t;
        if (!(w > 0. && std::isfinite(w)))
            throw std::overflow_error("basis exchange");
        const double c = t * a / w;
        d[j] = w;
        d[i] = a * b / w;
        mu[i][j] = c;
        for (int k = 0; k < j; ++k)
            std::swap(mu[i][k], mu[j][k]);
        for (int k = i + 1; k < rank; ++k) {
            double z = mu[k][i];
            mu[k][i] = mu[k][j] - t * z;
            mu[k][j] = z + c * mu[k][i];
        }
        std::swap(vectors[i], vectors[j]);
        if (++swaps > 8000000)
            throw std::overflow_error("lattice swap budget");
    }
    // Full size reduction can involve large, cancelling integer coefficients
    // in the graph embedding. Accumulate row operations in Z/(2^64) using
    // unsigned arithmetic and require small signed representatives at exit.
    // We verify every selected null row and final sign vector over Z.
    void shorten(int i, vector<std::uint64_t> &work) {
        bool touched = false;
        for (int j = i - 1; j >= 0; --j) {
            double val = mu[i][j];
            if (abs(val) <= 0.5000001)
                continue;
            if (!(abs(val) < 0x1p48))
                throw std::overflow_error("wide coefficient");
            const int64_t c = int64_t(std::floor(val + .5));
            if (!touched) {
                for (int k = 0; k < columns; ++k)
                    work[k] = std::uint64_t(vectors[i][k]);
                touched = true;
            }
            ++additions;
            for (int k = 0; k < columns; ++k)
                work[k] -= std::uint64_t(c) * std::uint64_t(vectors[j][k]);
            for (int k = 0; k < j; ++k)
                mu[i][k] -= double(c) * mu[j][k];
            mu[i][j] -= double(c);
        }
        if (touched)
            for (int k = 0; k < columns; ++k) {
                auto mag = (std::min)(work[k], std::uint64_t(0) - work[k]);
                if (mag > 1000000000)
                    throw std::overflow_error("wide row");
                vectors[i][k] = mag == work[k] ? int(mag) : -int(mag);
            }
    }
    void lll(int start = 1) {
        vector<std::uint64_t> work(columns);
        for (int i = std::max(1, start); i < rank;) {
            if (columns == 2 * rank)
                shorten(i, work);
            else
                for (int j = i - 1; j >= 0; --j)
                    if (abs(mu[i][j]) > 0.5000001)
                        axpy(i, j, -nearest(mu[i][j]));
            double t = mu[i][i - 1];
            if (d[i] < (0.99 - t * t) * d[i - 1]) {
                exchange(i);
                i = std::max(1, i - 1);
            } else
                ++i;
        }
    }
    // A projected vector with a unit coefficient can replace that basis
    // row while preserving the integer lattice. Move the pivot to the end
    // so that all elementary additions are lower triangular.
    void insert(int lo, int hi, const Spins &z) {
        int p = hi - 1;
        while (p >= lo && abs(z[p]) != 1)
            --p;
        expect(p >= lo, "missing unit pivot");
        for (int k = p + 1; k < hi; ++k)
            exchange(k);
        for (int k = lo; k < hi - 1; ++k)
            axpy(hi - 1, k, z[p] * z[k + (k >= p)]);
        for (int k = hi - 1; k > lo; --k)
            exchange(k);
        lll(lo);
    }
};

// Limit a projected block by visits. The zero prefix is skipped by
// symmetry until the first nonzero coefficient. Only insert a vector if
// the elementary transformation is unimodular.
struct Reduce {
    Basis &b;
    Spins z, found;
    int lo = 0, hi = 0, nodes = 0, limit = 0;
    int64_t total = 0;
    double radius = 0.;
    bool changed = false;
    explicit Reduce(Basis &basis) : b(basis), z(b.rank), found(b.rank) {}
    void dfs(int i, double used, bool nonzero, bool unit) {
        if (i < lo) {
            if (unit && used < radius) {
                found = z;
                changed = true;
                radius = used;
            }
            return;
        }
        if (nodes >= limit)
            return;
        ++nodes;
        double c = 0.;
        for (int j = i + 1; j < hi; ++j)
            c -= b.mu[j][i] * z[j];
        int h = nearest(c), sgn = h < c ? 1 : -1;
        for (int k = 0; nodes < limit; ++k) {
            int v = h + (k % 2 ? (k + 1) / 2 : -k / 2) * sgn;
            double u = used + (v - c) * (v - c) * b.d[i];
            if (u >= radius)
                break;
            if (!nonzero && v < 0)
                continue;
            z[i] = v;
            dfs(i - 1, u, nonzero || v != 0, unit || abs(v) == 1);
        }
    }
    int tour(int width, int cap) {
        int gains = 0;
        for (lo = 0; lo + 1 < b.rank; ++lo) {
            hi = std::min(b.rank, lo + width);
            limit = cap;
            nodes = 0;
            radius = .99 * b.d[lo];
            changed = false;
            dfs(hi - 1, 0., false, false);
            total += nodes;
            if (changed) {
                b.insert(lo, hi, found);
                ++gains;
            }
        }
        b.rebuild();
        b.lll();
        return gains;
    }
};

// Short rows of [I | scale G] with zero tail give integer null vectors.
// Incomplete extraction is a heuristic failure, never a proof of infeasibility.
inline Z extract(const Z &g, const Spins &row_order, int scale) {
    const int n = int(g.size());
    Z embedding(n, Spins(2 * n));
    for (int i = 0; i < n; ++i) {
        int r = row_order[i];
        embedding[i][r] = 1;
        for (int j = 0; j < n; ++j)
            embedding[i][n + j] = scale * g[r][j];
    }
    Basis aux(std::move(embedding));
    Z out;
    for (int stage = 0; stage < 4; ++stage) {
        if (stage) {
            for (Spins &row : aux.vectors)
                for (int j = n; j < 2 * n; ++j)
                    row[j] = narrow(8LL * row[j]);
            aux.rebuild();
        }
        aux.lll();
        aux.rebuild();
        aux.lll();
        out.clear();
        for (const auto &row : aux.vectors) {
            if (std::any_of(row.begin() + n, row.end(), [](int a) { return a != 0; }))
                continue;
            out.emplace_back(row.begin(), row.begin() + n);
            expect(kernel(g, out.back()), "kernel extraction");
        }
        if (int(out.size()) == n - g[0][0])
            break;
    }
    return out;
}

// Solve K^T p = 1 over GF(2). A sign witness can only occur in z = p + 2 Z^r.
inline Spins parity(const Basis &b) {
    int n = b.columns, r = b.rank;
    vector<vector<unsigned char>> a(n, vector<unsigned char>(r + 1, 1));
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < r; ++j)
            a[i][j] = static_cast<unsigned char>(b.vectors[j][i] & 1);
    for (int col = 0; col < r; ++col) {
        int t = col;
        while (t < n && !a[t][col])
            ++t;
        if (t == n)
            return {};
        std::swap(a[col], a[t]);
        for (int i = 0; i < n; ++i)
            if (i != col && a[i][col])
                for (int j = col; j <= r; ++j)
                    a[i][j] ^= a[col][j];
    }
    for (int i = r; i < n; ++i)
        if (a[i][r])
            return {};
    Spins p(r);
    for (int i = 0; i < r; ++i)
        p[i] = a[i][r];
    return p;
}

inline Spins image(const Z &rows, const Spins &z) {
    Spins x(rows[0].size());
    for (int i = 0; i < int(z.size()); ++i)
        if (z[i])
            for (int j = 0; j < int(x.size()); ++j)
                x[j] = narrow(x[j] + int64_t(z[i]) * rows[i][j]);
    return x;
}

// A second representation joins the even and all-odd cosets. A short
// odd row will automatically have only +/-1 coordinates at norm sqrt(n).
inline Z uniform_lattice(const Basis &b, const Spins &p) {
    auto out = b.vectors;
    int h = 0;
    while (h < b.rank && !p[h])
        ++h;
    expect(h != b.rank, "missing parity");
    out[h] = image(b.vectors, p);
    for (int i = 0; i < b.rank; ++i)
        if (i != h)
            for (int &x : out[i])
                x = narrow(2LL * x);
    return out;
}
} // namespace dense
} // namespace pc
