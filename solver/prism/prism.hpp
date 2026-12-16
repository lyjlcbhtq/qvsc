#pragma once
#include "walk.hpp"
#include "circle.hpp"
#include "gauge.hpp"

namespace prism {
struct Search {
    const Graph &g;
    pc::Witness &out;
    const int n, m;
    const Links adj;
    Stream seq;
    Forest trees;
    Gauge gauge;
    Cooling cool;
    vector<Sample> pool;
    vector<int> order, buffer;
    int radius = 0;
    const bool dense;
    const int capacity;

    Search(const Graph &a, pc::Witness &report)
        : g(a), out(report), n(g.n), m(int(g.edges.size())), adj(g.adjacent()),
          seq{0xFA73879A7DE3D5F1ULL ^ (std::uint64_t(n) << 32) ^ unsigned(m)},
          trees(adj), gauge(adj), cool(adj), order(n), dense(m > 32*n), capacity(dense ? 18 : 28) {
        std::iota(order.begin(), order.end(), 0);
        for (const auto &row : adj) {
            int bound = 0;
            for (auto [v, w] : row) {
                (void)v;
                bound += std::abs(w);
            }
            radius = std::max(radius, bound);
        }
        if (radius > 160 || dense) radius = 0;
        pool.reserve(capacity+1);
        buffer.reserve(n);
    }
    Spins initial() {
        Spins v(n);
        for (int &x : v) x = (seq.next() >> 63) ? 1 : -1;
        return v;
    }
    // Near-identical cuts compete for the same position. Of the others,
    // weaker but more isolated solutions have a place beside high scores.
    bool keep(const Position &p) {
        if (p.value > out.value) {
            pc::expect(g.cut(p.x) == p.value, "inconsistent incumbent");
            if (out.submit(p.x)) return true;
        }
        int close = -1, distance = std::max(2, n / (dense ? 25 : 45));
        for (int i = 0; i < int(pool.size()); ++i) {
            const int d = lantern::difference(p.x, pool[i].x);
            const int dist = std::min(d, n - d);
            if (dist < distance) {
                distance = dist;
                close = i;
            }
        }
        if (close >= 0) {
            if (p.value < pool[close].value ||
                (p.value == pool[close].value && (distance == 0 || seq.index(4) != 0)))
                return false;
            pool.erase(pool.begin()+close);
        }
        auto pos = std::find_if(pool.begin(), pool.end(),
            [&](const auto &s) { return s.value < p.value; });
        pool.insert(pos, {p.x, p.value});
        if (int(pool.size()) > capacity) {
            int who = capacity;
            if (seq.index(5) == 0) {
                const int i = capacity - 2 - seq.index(capacity / 3);
                const int j = i + 1;
                const int d = lantern::difference(pool[i].x, pool[j].x);
                if (std::min(d, n-d) < n / 8) who = j;
            }
            pool.erase(pool.begin()+who);
        }
        return false;
    }

    void bridge(Position &p, const Spins &guide, int count, bool cycles = false) {
        for (int i = 0; i < count; ++i) {
            shuffle(order, seq);
            if (!(i & 1)) {
                buffer.clear();
                for (int k : order) if (p.x[k] != guide[k]) buffer.push_back(k);
                for (int k : order) if (p.x[k] == guide[k]) buffer.push_back(k);
            }
            const auto &priority = (i & 1) ? order : buffer;
            if (cycles && i == 0) {
                gauge.select(priority);
                gauge.optimize(p);
            } else {
                trees.select(priority);
                trees.optimize(p, guide);
            }
            if (p.value >= g.bound) break;
        }
    }
    // Recombine at the scale of induced components, then diversify with
    // a coherent subset of disagreements or a connected perturbation.
    void perturb(Position &p, const Spins &guide, int mode, int stall) {
        if (mode % 3 != 0) {
            combine(p, guide, adj, seq);
            if (p.value >= g.bound) return;
        }
        const int span = stall < 15 ? 50 : (stall < 60 ? 25 : 12);
        const int length = 2 + seq.index(2 + n / span);
        if (mode % 3 == 1) {
            if (mode & 1) return;
            int k = 0;
            shuffle(order, seq);
            for (int i : order) {
                if (p.x[i] != guide[i]) {
                    p.flip(adj, i);
                    if (++k >= length) break;
                }
            }
        } else if (mode % 3 == 2 && !dense) {
            int i = seq.index(n);
            for (int k = 0; k < length; ++k) {
                p.flip(adj, i);
                if (!adj[i].empty() && seq.index(8))
                    i = adj[i][seq.index(int(adj[i].size()))].first;
                else i = seq.index(n);
            }
        } else {
            for (int k = 0; k < length; ++k) p.flip(adj, seq.index(n));
        }
    }
    void exact_block(Position &p, const Spins &guide) {
        shuffle(order, seq);
        vector<int> pick;
        pick.reserve(14);
        for (int i : order) {
            if (p.x[i] != guide[i]) {
                pick.push_back(i);
                if (pick.size() == 14) break;
            }
        }
        if (pick.size() < 14) {
            for (int i : order) {
                if (p.x[i] == guide[i]) {
                    pick.push_back(i);
                    if (pick.size() == 14) break;
                }
            }
        }
        lantern::repair(p, adj, pick);
    }
    void finish(Position &p, int pairs) {
        if (p.value >= g.bound) return;
        if (radius) polish<true>(g, adj, p, seq, radius, pairs);
        else polish<false>(g, adj, p, seq, radius, pairs);
    }
    void tabu(Position &p, int phase) {
        if (p.value >= g.bound) return;
        const int base = phase % 4 == 0 ? 40 : (phase % 4 == 1 ? 12 : 23);
        const int tenure = std::min(n - 1, 3 + seq.index(1 + 2 * n / base));
        const int patience = (2 + seq.index(5)) * n;
        const int steps = 3 * patience;
        if (radius) walk<true>(g, adj, p, seq, radius, tenure, steps, patience);
        else walk<false>(g, adj, p, seq, radius, tenure, steps, patience);
    }

    int rounds() const {
        // Four times the initial cap, chosen on generated graphs. The search
        // always stops when a published incumbent reaches the input target.
        const int size = n + m / 8;
        if (dense) return 4 * std::clamp(9300000 / size, 74, 2500);
        if (radius) return 4 * std::clamp(5600000 / size, 220, 3700);
        return 4 * std::clamp(2000000 / n, 160, 3000);
    }
    void run(int limit = -1) {
        pc::expect(n >= 16, "use small solver below 16");
        if (limit < 0) limit = rounds();
        Position baseline(g, Spins(n, 1));
        finish(baseline, dense ? 2 : 12);
        if (keep(baseline)) return;
        int idle = 0;
        for (int t = 0; t < limit; ++t) {
            const int old = out.value, k = int(pool.size());
            const int i = t % 4 ? std::min(seq.index(k), seq.index(k)) : 0;
            const int j = (i + 1 + seq.index(std::max(1, k-1))) % k;
            const auto guide = lantern::align(pool[i].x, pool[j].x);
            const bool cold = t < 6 || !(t % 7) || (idle >= 32 && t % 5 == 2);
            const int mode = t % 12;
            Spins start;
            if (mode == 0 || mode == 9 || (t < 20 && mode == 3)) {
                start = circle(g, adj, seq, pool[i].x, guide, order,
                               dense ? 42 : 78, cold || mode == 0);
            } else if (cold) start = initial();
            else start = pool[i].x;
            Position p(g, start);
            if (p.value >= g.bound && keep(p)) return;
            if (!cold && mode != 0 && mode != 9 && mode != 3)
                perturb(p, guide, t + 2 * (t / 12), idle);
            if (p.value >= g.bound && keep(p)) return;
            if (mode == 2 || mode == 5 || mode == 8 || mode == 11) {
                // Geometrically spaced cooling lengths. Only a subset of
                // the runs starts at an elevated temperature from scratch.
                const int levels = 1 << ((t / 3 + t / 12) % 4);
                double heat = cold ? .82 : (mode == 2 ? .31 : .16 + .10 * seq.index(3));
                cool.run(g, adj, p, seq, order, heat, (dense ? 120 : 256) * levels);
            } else if (mode == 4 || mode == 10) {
                if (dense) exact_block(p, guide);
                else bridge(p, guide, 3, true);
            }
            if (p.value >= g.bound && keep(p)) return;
            if (!dense && mode != 1 && mode != 7) {
                bridge(p, guide, 1);
                if (p.value >= g.bound && keep(p)) return;
            }
            finish(p, dense ? 1 : 6);
            if (keep(p)) return;
            tabu(p, t);
            if (p.value >= g.bound && keep(p)) return;
            if (!dense && mode % 3 != 0) {
                const auto other = lantern::align(p.x, pool.front().x);
                combine(p, other, adj, seq);
                if (p.value >= g.bound && keep(p)) return;
                bridge(p, other, 2, mode == 1 || mode == 8);
            }
            finish(p, dense ? 1 : 8);
            if (keep(p)) return;
            idle = out.value > old ? 0 : idle+1;
            if (idle >= 96 && int(pool.size()) > capacity/2) {
                pool.resize(capacity/3);
                idle = 15;
            }
        }
    }
};
} // namespace prism
