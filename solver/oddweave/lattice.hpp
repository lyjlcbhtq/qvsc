#pragma once
#include "model.hpp"

namespace market {

inline double dot(const Reals &a, const Reals &b) {
    double v = 0.;
    for (int i = 0; i < int(a.size()); ++i)
        v += a[i] * b[i];
    return v;
}

// Row operations and adjacent GSO updates adapted from the workspace's
// earlier qvsc-maxcut lattice solver. q is current only just after rebuild().
struct Basis {
    Matrix rows;
    int r, dim;
    RealMatrix mu, q;
    Reals d;
    int swaps = 0;

    explicit Basis(Matrix a)
        : rows(std::move(a)), r(int(rows.size())), dim(int(rows.at(0).size())),
          mu(r, Reals(r)), q(r, Reals(dim)), d(r) {
        rebuild();
    }
    void rebuild() {
        for (int i = 0; i < r; ++i) {
            Reals &v = q[i];
            for (int k = 0; k < dim; ++k)
                v[k] = rows[i][k];
            for (int j = 0; j < i; ++j) {
                double a = dot(v, q[j]) / d[j];
                mu[i][j] = a;
                for (int k = 0; k < dim; ++k)
                    v[k] -= a * q[j][k];
            }
            d[i] = dot(v, v);
            guard(d[i] > 1e-13 && std::isfinite(d[i]), "degenerate basis");
        }
    }
    void add(int i, int j, int c) {
        if (!c)
            return;
        for (int k = 0; k < dim; ++k)
            rows[i][k] = narrow(rows[i][k] + int64_t(c) * rows[j][k]);
        for (int k = 0; k < j; ++k)
            mu[i][k] += c * mu[j][k];
        mu[i][j] += c;
    }
    void swap_adjacent(int i) {
        const int j = i - 1;
        double a = d[j], b = d[i], t = mu[i][j], w = b + t * t * a;
        guard(w > 0 && std::isfinite(w) && ++swaps <= 3000000, "basis exchange");
        double u = t * a / w;
        d[i] = a * b / w;
        d[j] = w;
        mu[i][j] = u;
        for (int h = 0; h < j; ++h)
            std::swap(mu[i][h], mu[j][h]);
        for (int k = i + 1; k < r; ++k) {
            double v = mu[k][i];
            mu[k][i] = mu[k][j] - t * v;
            mu[k][j] = v + u * mu[k][i];
        }
        std::swap(rows[i], rows[j]);
    }
    void lll(int start = 1) {
        for (int i = std::max(1, start); i < r;) {
            int j = i - 1;
            if (abs(mu[i][j]) > .50000001)
                add(i, j, -rounded(mu[i][j]));
            if (d[i] < (.995 - mu[i][j] * mu[i][j]) * d[j]) {
                swap_adjacent(i);
                i = std::max(1, i - 1);
            } else {
                for (--j; j >= 0; --j)
                    if (abs(mu[i][j]) > .50000001)
                        add(i, j, -rounded(mu[i][j]));
                ++i;
            }
        }
    }

    // z has a unit pivot. The primal operation replaces the pivot row
    // by +/- sum(z_j b_j). For a dual pivot apply the inverse transpose
    // to the primal basis, which still needs only integral row operations.
    void insert(int lo, const Row &z, bool dual) {
        int hi = lo + int(z.size());
        if (!dual) {
            int p = hi - 1;
            while (p >= lo && abs(z[p - lo]) != 1)
                --p;
            guard(p >= lo, "primal pivot");
            for (int j = p + 1; j < hi; ++j)
                swap_adjacent(j);
            for (int j = lo; j < hi - 1; ++j)
                add(hi - 1, j, z[p - lo] * z[j - lo + (j >= p)]);
            for (int j = hi - 1; j > lo; --j)
                swap_adjacent(j);
        } else {
            int p = lo;
            while (p < hi && abs(z[p - lo]) != 1)
                ++p;
            guard(p < hi, "dual pivot");
            for (int j = p; j > lo; --j)
                swap_adjacent(j);
            for (int j = lo + 1; j < hi; ++j)
                add(j, lo, -z[p - lo] * z[j - lo - (j <= p)]);
            for (int j = lo + 1; j < hi; ++j)
                swap_adjacent(j);
        }
        lll(lo);
    }
    Row combine(const Row &z, const Row &offset) const {
        Row x(dim);
        for (int k = 0; k < dim; ++k) {
            int64_t s = offset.empty() ? 0 : offset[k];
            for (int i = 0; i < r; ++i)
                s += int64_t(z[i]) * rows[i][k];
            x[k] = narrow(s);
        }
        return x;
    }
    // Babai rounding in a freshly orthogonalized basis.
    Row nearest(const Reals &t) const {
        Row z(r);
        for (int i = r - 1; i >= 0; --i) {
            double v = dot(t, q[i]) / d[i];
            for (int j = i + 1; j < r; ++j)
                v -= mu[j][i] * z[j];
            z[i] = rounded(v);
        }
        return z;
    }
};

struct Affine {
    Matrix kernel;
    Row offset;
};

// Reduce [I | scale * A^T]. If the nonzero tails are independent, their
// coefficients are forced by b, and the zero tails span the integer kernel.
inline Affine extract(const Problem &p, int index) {
    const int n = p.n, m = p.m;
    Row perm = ordering(n, index);
    Matrix graph(n, Row(n + m));
    int scale = 8;
    for (int j = 0; j < n; ++j) {
        graph[j][perm[j]] = 1;
        for (int i = 0; i < m; ++i)
            graph[j][n + i] = scale * p.a[i][perm[j]];
    }
    Basis b(std::move(graph));
    for (int stage = 0; stage < 3; ++stage) {
        if (stage > 0) {
            scale *= 8;
            for (auto &row : b.rows)
                for (int j = n; j < n + m; ++j)
                    row[j] = narrow(8LL * row[j]);
            b.rebuild();
        }
        b.lll();
        b.rebuild();
        b.lll();
        Matrix tails, kernel;
        Row active;
        for (int j = 0; j < n; ++j) {
            const Row &u = b.rows[j];
            Row a(u.begin() + n, u.end());
            if (std::any_of(a.begin(), a.end(), [](int v) { return v != 0; })) {
                for (int &v : a)
                    v /= scale;
                tails.push_back(std::move(a));
                active.push_back(j);
            } else {
                kernel.emplace_back(u.begin(), u.begin() + n);
                guard(p.satisfies(kernel.back(), true), "kernel row");
            }
        }
        if (int(tails.size()) > m || tails.empty())
            continue;
        try {
            Basis tail(std::move(tails));
            Row z = tail.nearest(Reals(p.b.begin(), p.b.end()));
            Row c(n);
            for (int j = 0; j < int(z.size()); ++j)
                c[active[j]] = z[j];
            Row x = b.combine(c, {});
            x.resize(n);
            if (p.satisfies(x, false))
                return {std::move(kernel), std::move(x)};
        } catch (const std::overflow_error &) {
            // A nearly dependent tail can still split at a larger scale.
        }
    }
    throw std::overflow_error("affine extraction");
}

struct Target {
    Reals center;
    double radius;
};

// Translate by a nearby lattice point to keep the real decoder coordinates
// small. Charge the distance outside the row span exactly once.
// recenter() requires current b.q, hence a rebuild after the last insertion.
inline Target recenter(const Basis &b, Row &offset, const Reals &goal, double radius2) {
    Reals t(b.dim);
    for (int k = 0; k < b.dim; ++k)
        t[k] = goal[k] - offset[k];
    offset = b.combine(b.nearest(t), offset);
    for (int k = 0; k < b.dim; ++k)
        t[k] = goal[k] - offset[k];
    Reals center(b.r);
    for (int i = 0; i < b.r; ++i) {
        center[i] = dot(t, b.q[i]) / b.d[i];
        for (int k = 0; k < b.dim; ++k)
            t[k] -= center[i] * b.q[i][k];
    }
    double radius = radius2 - dot(t, t);
    guard(radius >= -1e-7, "outside binary sphere");
    return {std::move(center), std::max(0., radius)};
}

inline Target refresh(const Basis &b, Row &offset) {
    return recenter(b, offset, Reals(b.dim, .5), .25 * b.dim);
}

} // namespace market
