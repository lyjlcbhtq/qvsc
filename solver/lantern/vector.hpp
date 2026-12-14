#pragma once

#include "common.hpp"
namespace lantern {
namespace vector_detail {

// SplitMix64 with explicit integer and polar sampling for repeatable restarts.
struct Stream {
    std::uint64_t state;
    std::uint64_t next() {
        auto z = (state += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    int index(int count) {
        return int((next() >> 32) * unsigned(count) >> 32);
    }
    double symmetric() {
        return double(next() >> 11) * (2.0 / 9007199254740992.0) - 1.0;
    }
};

template <int D> struct Embedding {
    static_assert(D % 2 == 0, "polar sampling uses coordinate pairs");
    using Vec = std::array<double, D>;
    std::vector<Vec> rows;
    Stream &rng;

    static double dot(const Vec &x, const Vec &y) {
        double result = 0;
        for (int j = 0; j < D; ++j)
            result += x[j] * y[j];
        return result;
    }
    static void scale(Vec &x, double factor) {
        for (auto &v : x)
            v *= factor;
    }
    Vec direction() {
        Vec x;
        for (int j = 0; j < D; j += 2) {
            double p, q, t;
            do {
                p = rng.symmetric();
                q = rng.symmetric();
                t = p * p + q * q;
            } while (t >= 1.0 || t == 0.0);
            const double f = std::sqrt(-2.0 * std::log(t) / t);
            x[j] = p * f;
            x[j + 1] = q * f;
        }
        scale(x, 1.0 / std::sqrt(dot(x, x)));
        return x;
    }

    // Minimize sum w_ij <v_i,v_j> on the product of unit spheres.
    // The perturbation is shared by both endpoints and preserves the edge sign.
    Embedding(const pc::Graph &g, Stream &stream, double noise) : rows(g.n), rng(stream) {
        std::vector<std::vector<std::pair<int, double>>> adj(g.n);
        for (auto e : g.edges) {
            const double w = e.w * (1.0 + noise * rng.symmetric());
            adj[e.u].emplace_back(e.v, w);
            adj[e.v].emplace_back(e.u, w);
        }
        for (auto &v : rows)
            v = direction();
        std::vector<int> order(g.n);
        std::iota(order.begin(), order.end(), 0);
        for (int pass = 0; pass < 40; ++pass) {
            for (int i = g.n - 1; i > 0; --i)
                std::swap(order[i], order[rng.index(i + 1)]);
            const double beta = pass < 2 ? 0.0 : 0.65;
            double movement = 0;
            for (int i : order) {
                Vec h{};
                for (const auto &edge : adj[i]) {
                    const Vec &u = rows[edge.first];
                    for (int j = 0; j < D; ++j)
                        h[j] -= edge.second * u[j];
                }
                const double norm2 = dot(h, h);
                if (norm2 < 1e-24)
                    continue;
                // Extrapolate past the row minimizer and return to the sphere.
                scale(h, (1.0 + beta) / std::sqrt(norm2));
                for (int j = 0; j < D; ++j)
                    h[j] -= beta * rows[i][j];
                scale(h, 1.0 / std::sqrt(dot(h, h)));
                movement += 1.0 - dot(rows[i], h);
                rows[i] = h;
            }
            if (movement < 1e-11)
                break;
        }
    }

    // Rotate a normal a*cos(t)+b*sin(t) from 0 to pi. Each spin flips
    // once, in ascending order of -cot(t) = <v,b>/<v,a>. Ties use vertex ID.
    void project(pc::Spins &x, std::vector<int> &order, bool anchor) {
        const int n = int(rows.size());
        const Vec a = anchor ? rows[rng.index(n)] : direction();
        const Vec b = direction();
        std::vector<std::pair<double, int>> crossing(n);
        for (int i = 0; i < n; ++i) {
            const double p = dot(rows[i], a), q = dot(rows[i], b);
            x[i] = (p == 0 ? q : p) < 0 ? -1 : 1;
            crossing[i] = {p == 0 ? std::numeric_limits<double>::infinity() : q / p, i};
        }
        std::sort(crossing.begin(), crossing.end());
        for (int i = 0; i < n; ++i)
            order[i] = crossing[i].second;
    }
};

struct Candidate {
    int score;
    pc::Spins spins;
};

template <int D, class Emit>
bool batch(const pc::Graph &g, const pc::Links &adj, Stream &rng, double noise,
           std::vector<pc::Spins> &seen, Emit &emit) {
    Embedding<D> model(g, rng, noise);
    std::vector<Candidate> pool;
    const int n = g.n;
    pc::Spins x(n);
    std::vector<int> order(n), score(n);
    for (int trial = 0; trial < 16; ++trial) {
        model.project(x, order, trial % 3 == 2);
        score[0] = g.cut(x);
        const pc::Spins start = x;
        int best = 0;
        // The all-flipped endpoint is the complement of the start.
        for (int k = 1; k < n; ++k) {
            const int i = order[k - 1];
            int field = 0;
            for (auto e : adj[i])
                field += e.second * x[e.first];
            score[k] = score[k - 1] + x[i] * field;
            x[i] *= -1;
            if (score[k] > score[best])
                best = k;
        }
        auto collect = [&](int k) {
            pc::Spins s = start;
            for (int j = 0; j < k; ++j)
                s[order[j]] *= -1;
            if (s[0] < 0)
                for (int &v : s)
                    v *= -1;
            pool.push_back({score[k], std::move(s)});
        };
        collect(best);
        // Prefix distance equals Hamming distance up to complementation.
        if (trial % 4 == 0) {
            int alternate = -1;
            for (int k = 0; k < n; ++k) {
                const int gap = std::abs(k - best);
                if (4 * std::min(gap, n - gap) >= n && (alternate < 0 || score[k] > score[alternate]))
                    alternate = k;
            }
            if (alternate >= 0)
                collect(alternate);
        }
    }
    std::stable_sort(pool.begin(), pool.end(), [](const Candidate &a, const Candidate &b) {
        return a.score > b.score;
    });
    for (const auto &c : pool) {
        if (std::find(seen.begin(), seen.end(), c.spins) != seen.end())
            continue;
        seen.push_back(c.spins);
        if (emit(c.spins))
            return true;
    }
    return false;
}
} // namespace vector_detail

template <class Emit> void vector_sweep(const pc::Graph &g, int round, Emit emit) {
    if (g.n < 1)
        return;
    vector_detail::Stream rng{0x7925e863e4cfa2b1ULL ^ (std::uint64_t(g.n) << 32) ^ unsigned(round)};
    const auto adj = g.adjacent();
    std::vector<pc::Spins> seen;
    const double noise = 0.10 + 0.06 * (unsigned(round) % 3);
    if (round % 2 == 0) {
        if (vector_detail::batch<8>(g, adj, rng, 0, seen, emit))
            return;
        vector_detail::batch<4>(g, adj, rng, noise, seen, emit);
    } else {
        if (vector_detail::batch<4>(g, adj, rng, 0, seen, emit))
            return;
        vector_detail::batch<8>(g, adj, rng, noise, seen, emit);
    }
}
} // namespace lantern
