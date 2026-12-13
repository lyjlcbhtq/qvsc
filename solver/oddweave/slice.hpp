#pragma once
#include "lattice.hpp"

namespace market {

// The local central limit estimate for the number of binary witnesses is
// 2^n (2/pi)^(m/2) / sqrt(det(A A^T)). It serves only to choose independent
// subproblems. A planted solution, in particular, need not obey this model.
inline int spare_bits(const Problem &p) {
    if (p.n < 84 || p.n <= p.m)
        return 0;
    try {
        Basis frame(p.a);
        double bits = p.n + .5 * p.m * std::log2(2. / 3.14159265358979323846);
        for (double d : frame.d)
            bits -= .5 * std::log2(d);
        return std::clamp(int(std::floor(bits)), 0, 30);
    } catch (const std::overflow_error &) {
        return 0;
    }
}

// Conditional residual search. The local central limit estimate is used
// here with its sign intact. A negative log-density is common. A residual
// ball contains many integer right hand sides, and buys bits we can fix
// while retaining a plausible number of solutions in a smaller lattice.
inline int residual_locks(const Problem &p, int slack, int reserve) {
    if (p.n < 76 || !slack)
        return 0;
    Basis frame(p.a);
    // pi cancels between the Gaussian factor and the m-ball volume.
    const double half = .5 * p.m;
    double bits = p.n + half * std::log2(2. * slack)
                - std::lgamma(1. + half) / std::log(2.);
    for (double v : frame.d)
        bits -= .5 * std::log2(v);
    const int max_lock = std::min(92, p.n - std::max(60, 3 * p.m));
    if (max_lock <= 0) return 0;
    int lock = 0;
    for (int j = 0; j < 4; ++j) {
        double correction = half * std::log2(double(p.n) / (p.n - lock));
        lock = std::clamp(int(std::floor(bits - reserve + correction)), 0, max_lock);
    }
    return lock;
}

// Balance the fixed signs in the metric of the free columns. For one
// assignment let g=2*sum(fixed, selected)+sum(free)-2*b, and let L be
// the Cholesky factor of A_free*A_free^T. Minimizing ||L^-1 g||^2 puts
// the conditional RHS near the center of the free binary distribution.
// Local descent is used here since the number of locks can be large.
inline Row balance_prefix(const RealMatrix &delta, Mixer &mix) {
    const int k = int(delta.size()) - 1;
    const int m = int(delta.back().size());
    Row best(k);
    RealMatrix gram(k, Reals(k));
    for (int j = 0; j < k; ++j)
        for (int i = 0; i <= j; ++i)
            gram[i][j] = gram[j][i] = dot(delta[i], delta[j]);
    double low = 1.e100;
    for (int trial = 0; trial < 24; ++trial) {
        Row x(k);
        Reals r = delta.back();
        // Half the starts use shuffled greedy signs, the rest independent.
        for (int j : mix.order(k)) {
            x[j] = trial % 2 ? mix.below(2) : int(2.*dot(delta[j],r) + gram[j][j] < 0.);
            if (x[j])
                for (int t = 0; t < m; ++t)
                    r[t] += delta[j][t];
        }
        Reals cost(k);
        for (int iteration = 0; iteration < 2*k + 8; ++iteration) {
            int a = -1, b = -1;
            double change = -1.e-10;
            for (int j = 0; j < k; ++j) {
                double d = gram[j][j] + (x[j] ? -2. : 2.) * dot(delta[j],r);
                cost[j] = d;
                if (d < change) {
                    a = j; b = -1; change = d;
                }
                for (int i = 0; i < j; ++i) {
                    double y = d + cost[i] + (x[i] == x[j] ? 2. : -2.) * gram[j][i];
                    if (y < change) {
                        a = i; b = j; change = y;
                    }
                }
            }
            if (a < 0) break;
            for (int j : {a,b}) if (j >= 0) {
                x[j] ^= 1;
                for (int t = 0; t < m; ++t)
                    r[t] += x[j] ? delta[j][t] : -delta[j][t];
            }
        }
        double f = dot(r,r);
        if (f < low) {
            low = f;
            best = x;
        }
    }
    return best;
}

// A slice fixes a small set of coordinates and stores the exact map back
// to the original variable order. Failure of a slice says nothing about
// the unrestricted instance.
struct Slice {
    Problem p;
    Row order, bits;

    Slice(const Problem &original, int lock, Mixer &mix, bool wide = false)
        : p(original), bits(original.n) {
        if (lock == 0)
            return;
        guard(lock > 0 && lock <= (wide ? 92 : 20) && lock + p.m < p.n, "slice width");
        order = mix.order(p.n);
        p.n -= lock;
        for (int i = 0; i < p.m; ++i) {
            p.a[i].resize(p.n);
            for (int j = 0; j < p.n; ++j)
                p.a[i][j] = original.a[i][order[lock + j]];
        }

        // If e = A_F 1 - 2 b_F, the cost outside ker(A_F) equals
        // e^T (A_F A_F^T)^-1 e / 4. Whiten the columns once, then one
        // vector addition per Gray step suffices to rank all assignments.
        Basis frame(p.a);
        RealMatrix delta(lock + 1, Reals(p.m));
        for (int k = 0; k <= lock; ++k) {
            for (int i = 0; i < p.m; ++i) {
                double v = k == lock
                    ? std::accumulate(p.a[i].begin(), p.a[i].end(), -2 * p.b[i])
                    : 2 * original.a[i][order[k]];
                for (int j = 0; j < i; ++j)
                    v -= frame.mu[i][j] * delta[k][j];
                delta[k][i] = v;
            }
            for (int i = 0; i < p.m; ++i)
                delta[k][i] /= std::sqrt(frame.d[i]);
        }
        if (wide) {
            const Row fixed = balance_prefix(delta, mix);
            for (int k = 0; k < lock; ++k) {
                bits[order[k]] = fixed[k];
                for (int i = 0; i < p.m; ++i)
                    p.b[i] -= fixed[k] * original.a[i][order[k]];
            }
            return;
        }
        Reals residual = delta.back();
        double best = dot(residual, residual);
        unsigned selected = 0;
        const unsigned stop = 1u << lock;
        for (unsigned t = 1; t < stop; ++t) {
            unsigned gray = t ^ (t >> 1);
            int bit = low_bit(t);
            const Reals &d = delta[bit];
            double sign = ((gray >> bit) & 1) ? 1. : -1.;
            double norm = 0.;
            for (int i = 0; i < p.m; ++i) {
                residual[i] += sign * d[i];
                norm += residual[i] * residual[i];
            }
            if (norm < best) {
                best = norm;
                selected = gray;
            }
        }
        for (int k = 0; k < lock; ++k) {
            bits[order[k]] = int((selected >> k) & 1);
            for (int i = 0; i < p.m; ++i)
                p.b[i] -= bits[order[k]] * original.a[i][order[k]];
        }
    }

    Row restore(const Row &x) const {
        guard(int(x.size()) == p.n, "slice dimension");
        if (order.empty()) return x;
        Row full = bits;
        int lock = int(order.size()) - p.n;
        for (int j = 0; j < p.n; ++j)
            full[order[lock + j]] = x[j];
        return full;
    }

    bool submit(Report &out, const Row &x) const {
        return out.submit(restore(x));
    }
};

// A row permutation and integer shears retain the *entire* kernel. Dense
// initial supports prevent LLL from inheriting a long triangular suffix of
// original binary coordinates from the graph extraction.
inline void scramble(Matrix &rows, Mixer &mix, int passes) {
    int r = int(rows.size());
    for (int it = 0; it < passes * r; ++it) {
        int u = mix.below(r);
        int v = mix.below(r);
        if (u == v)
            continue;
        int sign = mix.below(2) ? 1 : -1;
        for (int j = 0; j < int(rows[u].size()); ++j)
            rows[u][j] = narrow(rows[u][j] + int64_t(sign) * rows[v][j]);
    }
    for (int i = r - 1; i > 0; --i)
        std::swap(rows[i], rows[mix.below(i + 1)]);
}

// If the first occurrence of an original coordinate is a unit at row i,
// fixing z_i fixes that original bit. Such a suffix is not Gaussian.
// Its unavoidable cost is at least 1/4 per coordinate.
inline Row axial_suffix(const Basis &b, int variables = -1, int unit = 1) {
    if (variables < 0)
        variables = b.dim;
    Row column(b.r, -1);
    for (int j = 0; j < variables; ++j)
        for (int i = 0; i < b.r; ++i)
            if (b.rows[i][j] != 0) {
                if (abs(b.rows[i][j]) == unit)
                    column[i] = j;
                break;
            }
    int start = b.r;
    while (start > 0 && column[start - 1] >= 0)
        --start;
    column.erase(column.begin(), column.begin() + start);
    return column;
}

} // namespace market
