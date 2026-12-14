#pragma once
#include "common.hpp"

namespace pc {
namespace sparse {

// Throughout this file we MINIMIZE the pair energy. A strict or tied
// contraction always preserves at least one global minimizer.
struct Step {
    int vertex, parent, ratio;
    Row row;
};

class Reduction {
    vector<std::map<int, int>> adj;
    vector<Step> undo;
    vector<int> live;
    int count, shift = 0;
    void add(int i, int j, int w) {
        if (w == 0)
            return;
        expect(i != j, "loop");
        w += adj[i][j];
        if (w)
            adj[i][j] = adj[j][i] = w;
        else {
            adj[i].erase(j);
            adj[j].erase(i);
        }
    }
    void clear(int i) {
        for (auto [j, w] : adj[i]) {
            (void)w;
            expect(adj[j].erase(i) == 1, "asymmetry");
        }
        adj[i].clear();
        live[i] = 0;
        --count;
    }
    void contract(int i, int j, int w) {
        const int r = -sign(w);
        undo.push_back({i, j, r, {}});
        shift -= std::abs(w);
        for (auto [k, a] : adj[i])
            if (k != j)
                add(j, k, r * a);
        clear(i);
        ++merged;
    }
    // Eliminate a vertex of degree <= 3 by tabulating -abs(h) with one
    // neighbor fixed. Even parity of the initial weighted degrees means all
    // energy differences are multiples of four. Minimization preserves this.
    void exact(int i) {
        const int d = int(adj[i].size());
        Row nb(adj[i].begin(), adj[i].end());
        undo.push_back({i, -1, 0, nb});
        clear(i);
        ++removed;
        if (!d)
            return;
        int y0 = 0, y1 = 0, y2 = 0, y3 = 0;
        for (int y : {-1, 1})
            for (int z : {-1, 1}) {
                int e = -std::abs(nb[0].second + (d > 1 ? y * nb[1].second : 0) +
                                  (d > 2 ? z * nb[2].second : 0));
                y0 += e;
                y1 += y * e;
                y2 += z * e;
                y3 += z * y * e;
            }
        expect(y0 % 4 == 0 && y1 % 4 == 0 && y2 % 4 == 0 && y3 % 4 == 0, "need even weighted degrees");
        shift += y0 / 4;
        if (d > 1)
            add(nb[0].first, nb[1].first, y1 / 4);
        if (d > 2) {
            add(nb[0].first, nb[2].first, y2 / 4);
            add(nb[1].first, nb[2].first, y3 / 4);
        }
    }
    // Gauge vertex j so that the tested edge rewards alignment. Let a,b be
    // the external coupling vectors of i,j after the gauge change. If the
    // external fields oppose one another, obeying the bond costs at most
    // 2 min(|a.s|,|b.s|) <= 2 ||lambda a - (1-lambda)b||_1. Minimize
    // the convex piecewise-linear bound at its rational breakpoints.
    bool forced(int i, int j, int w) const {
        const int r = -sign(w), cap = std::abs(w);
        auto test = [&](int x, int y) {
            int64_t lhs = 0;
            for (auto [k, a] : adj[i])
                if (k != j) {
                    auto it = adj[j].find(k);
                    int b = (it == adj[j].end() ? 0 : it->second * r);
                    lhs += std::abs(int64_t(x) * a - int64_t(y) * b);
                }
            for (auto [k, b] : adj[j])
                if (k != i && !adj[i].count(k))
                    lhs += int64_t(y) * std::abs(b);
            return lhs <= int64_t(cap) * (x + y);
        };
        if (test(1, 0) || test(0, 1))
            return true;
        for (auto [k, a] : adj[i])
            if (k != j) {
                auto it = adj[j].find(k);
                if (it != adj[j].end() && int64_t(a) * it->second * r > 0 &&
                    test(std::abs(it->second), std::abs(a)))
                    return true;
            }
        return false;
    }

  public:
    int removed = 0, merged = 0;
    vector<int> old;
    Graph core{};
    explicit Reduction(const Graph &g) : adj(g.n), live(g.n, 1), count(g.n) {
        for (Edge e : g.edges)
            add(e.u, e.v, e.w);
        bool change;
        do {
            change = false;
            for (int i = 0; i < g.n; ++i)
                if (live[i]) {
                    if (adj[i].size() <= 3) {
                        exact(i);
                        change = true;
                        continue;
                    }
                    int partner = -1, bond = 0;
                    for (auto [j, w] : adj[i])
                        if (i < j && forced(i, j, w)) {
                            partner = j;
                            bond = w;
                            break;
                        }
                    if (partner != -1) {
                        if (adj[i].size() <= adj[partner].size())
                            contract(i, partner, bond);
                        else
                            contract(partner, i, bond);
                        change = true;
                    }
                }
        } while (change);
        Spins ids(g.n, -1);
        for (int i = 0; i < g.n; ++i)
            if (live[i]) {
                ids[i] = int(old.size());
                old.push_back(i);
            }
        core.n = count;
        for (int i : old)
            for (auto [j, w] : adj[i])
                if (i < j) {
                    core.edges.push_back({ids[i], ids[j], w});
                    core.weight += w;
                }
        int b = core.weight - (g.floor() - shift);
        expect(b % 2 == 0 && int(old.size()) == count, "reduction offset");
        core.bound = b / 2;
    }
    Spins lift(const Spins &compact) const {
        expect(int(compact.size()) == count, "core shape");
        Spins out(live.size(), 1);
        for (int j = 0; j < count; ++j)
            out[old[j]] = compact[j];
        for (auto it = undo.rbegin(); it != undo.rend(); ++it) {
            if (it->parent >= 0)
                out[it->vertex] = it->ratio * out[it->parent];
            else {
                int h = 0;
                for (auto [v, w] : it->row)
                    h += w * out[v];
                out[it->vertex] = -sign(h);
            }
        }
        return out;
    }
    void check(const Graph &g, const Spins &compact) const {
        expect(g.energy(lift(compact)) == shift + core.energy(compact), "reduction reconstruction");
    }
};

// A min-sum elimination plan for a low-width induced subgraph. When
// elimination would exceed the width limit, freeze one high-degree vertex
// at its current spin. Replay the same order for several incumbent cuts.
class BucketPlan {
    struct Bucket {
        int v;
        vector<int> bag;    // neighbors still free after eliminating v
        Row pins;           // original edges to frozen vertices
        vector<int> table;  // energy on v=+1 restricted to forward pair terms
        vector<int> summed; // workspace, then minimized prefix cost
        vector<unsigned char> arg;
        int parent = -1;
        vector<std::uint16_t> mask; // child context under each parent assignment
    };
    vector<Bucket> bins;

  public:
    vector<int> fixed;
    BucketPlan(const Links &graph, int width, int phase) {
        const int n = int(graph.size());
        expect(n > 0 && width >= 2 && width <= 10, "plan shape");
        vector<std::set<int>> a(n);
        for (int i = 0; i < n; ++i)
            for (auto [v, w] : graph[i]) {
                (void)w;
                a[i].insert(v);
            }
        int step = 2 * phase + 1;
        while (std::gcd(step, n) > 1)
            ++step;
        vector<int> key(n), inverse(n), rank(n, -1);
        std::set<pair<int, int>> q;
        auto deg = [&](int i) { return int(a[i].size()); };
        for (int i = 0; i < n; ++i) {
            key[i] = (i * step + 31 * phase) % n;
            inverse[key[i]] = i;
            q.insert({deg(i), key[i]});
        }
        while (!q.empty()) {
            bool freeze = q.begin()->first > width;
            auto best = freeze ? *q.rbegin() : *q.begin();
            const int i = inverse[best.second];
            q.erase(best);
            for (int j : a[i]) {
                q.erase({deg(j), key[j]});
                a[j].erase(i);
            }
            if (freeze)
                fixed.push_back(i);
            else {
                Bucket b{};
                b.v = i;
                b.bag.assign(a[i].begin(), a[i].end());
                rank[i] = int(bins.size());
                bins.push_back(std::move(b));
                for (int j : a[i])
                    for (int h : a[i])
                        if (j != h)
                            a[j].insert(h);
            }
            for (int j : a[i])
                q.insert({deg(j), key[j]});
        }
        // Remove the pins from the fill bags. The remaining variables form
        // a clique when each bucket is eliminated.
        for (auto &b : bins) {
            auto &bag = b.bag;
            bag.erase(std::remove_if(bag.begin(), bag.end(), [&](int i) { return rank[i] < 0; }),
                      bag.end());
            std::sort(bag.begin(), bag.end(), [&](int i, int j) { return rank[i] < rank[j]; });
            int size = 1 << int(bag.size());
            b.table.resize(size);
            b.arg.resize(size);
            b.summed.resize(2 * size);
            if (!bag.empty())
                b.parent = rank[bag.front()];
            for (auto [j, w] : graph[b.v]) {
                if (rank[j] < 0)
                    b.pins.push_back({j, w});
                else if (rank[j] > rank[b.v]) {
                    int slot = int(std::find(bag.begin(), bag.end(), j) - bag.begin());
                    expect(slot < int(bag.size()), "missing neighbor");
                    for (int x = 0; x < size; ++x)
                        b.table[x] += ((x >> slot) & 1) ? w : -w;
                }
            }
        }
        for (auto &b : bins)
            if (b.parent >= 0) {
                const auto &p = bins[b.parent];
                vector<int> positions{0};
                for (int i = 1; i < int(b.bag.size()); ++i) {
                    auto it = std::find(p.bag.begin(), p.bag.end(), b.bag[i]);
                    expect(it != p.bag.end(), "missing separator");
                    positions.push_back(int(it - p.bag.begin()) + 1);
                }
                b.mask.resize(p.summed.size());
                for (int x = 0; x < int(b.mask.size()); ++x) {
                    int bits = 0;
                    for (int j = 0; j < int(positions.size()); ++j)
                        bits |= ((x >> positions[j]) & 1) << j;
                    b.mask[x] = std::uint16_t(bits);
                }
            }
    }

    void improve(Spins &s, bool reverse_ties) {
        for (auto &b : bins)
            std::fill(b.summed.begin(), b.summed.end(), 0);
        for (auto &b : bins) {
            int h = 0;
            for (auto [j, w] : b.pins)
                h += w * s[j];
            const bool tiebreak = (s[b.v] > 0) != reverse_ties;
            for (int m = 0; m < int(b.table.size()); ++m) {
                const int z = h + b.table[m];
                int lo = b.summed[2 * m] - z, hi = b.summed[2 * m + 1] + z;
                b.arg[m] = (hi < lo || (hi == lo && tiebreak));
                b.summed[m] = std::min(hi, lo);
            }
            if (b.parent < 0)
                continue;
            auto &parent = bins[b.parent].summed;
            for (int x = 0; x < int(parent.size()); ++x)
                parent[x] += b.summed[b.mask[x]];
        }
        for (auto it = bins.rbegin(); it != bins.rend(); ++it) {
            int m = 0;
            for (int j = 0; j < int(it->bag.size()); ++j)
                if (s[it->bag[j]] > 0)
                    m |= 1 << j;
            s[it->v] = it->arg[m] ? 1 : -1;
        }
    }
};

// Rows of a Walsh matrix give deterministic sign patterns in vertex order.
inline int walsh(int i, int r) {
    unsigned v = unsigned(i & r);
    v ^= v >> 16;
    v ^= v >> 8;
    v ^= v >> 4;
    return (0x6996u >> (v & 15u)) & 1u ? -1 : 1;
}
inline Spins seed_field(const Links &a, int phase) {
    const int n = int(a.size());
    vector<double> u(n), v(n);
    Spins d(n), s(n);
    for (int i = 0; i < n; ++i) {
        for (auto [j, w] : a[i]) {
            (void)j;
            d[i] += std::abs(w);
        }
        u[i] = walsh(i, phase);
    }
    // Damped power iteration, followed by saturation to avoid localizing
    // all of the mass on one weakly connected part of the graph.
    for (int step = 0; step < 116; ++step) {
        double scale = 1.e-40;
        for (int i = 0; i < n; ++i) {
            double h = 0;
            for (auto [j, w] : a[i])
                h += w * u[j];
            v[i] = 0.35 * u[i] - 0.65 * h / std::max(1, d[i]);
            scale = std::max(scale, std::abs(v[i]));
        }
        for (int i = 0; i < n; ++i)
            u[i] = step < 32 ? v[i] / scale : std::clamp(1.25 * v[i], -1., 1.);
    }
    for (int i = 0; i < n; ++i)
        s[i] = u[i] >= 0 ? 1 : -1;
    return s;
}

// Constrain relative signs only where several local minima agree. The
// quotient contains every parent exactly, and flipping quotient vertices
// can move a domain much larger than a single bucket's free region.
inline Spins combine(const Graph &g, const Spins &a, const Spins &b, const Spins &c, int phase) {
    const int n = g.n;
    Spins parent(n), code(n);
    std::iota(parent.begin(), parent.end(), 0);
    for (int i = 0; i < n; ++i)
        code[i] = (a[i] == b[i] ? 1 : 0) + (a[i] == c[i] ? 2 : 0);
    auto root = [&](int i) {
        while (i != parent[i]) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    };
    for (auto [i, j, w] : g.edges)
        if (code[i] == code[j]) {
            if ((phase & 1) && a[i] * a[j] * w > 0)
                continue;
            int x = root(i), y = root(j);
            if (x != y)
                parent[y] = x;
        }
    Graph q{};
    Spins index(n, -1);
    for (int i = 0; i < n; ++i) {
        int r = root(i);
        if (index[r] < 0)
            index[r] = q.n++;
        index[i] = index[r];
    }
    int base = g.cut(a);
    q.bound = g.bound - base;
    for (auto [i, j, w] : g.edges)
        if (index[i] != index[j]) {
            int cost = a[i] * a[j] * w;
            q.edges.push_back({index[i], index[j], cost});
            q.weight += cost;
        }
    Reduction fold(q);
    Spins y(fold.core.n, 1);
    if (fold.core.n) {
        auto small = fold.core.adjacent();
        for (auto [k, ref] : std::array<pair<int, const Spins *>, 3>{{{0, &a}, {1, &b}, {2, &c}}}) {
            Spins projected(q.n);
            for (int i = 0; i < n; ++i)
                projected[index[i]] = (*ref)[i] * a[i];
            Spins z = y;
            for (int i = 0; i < fold.core.n; ++i)
                z[i] = projected[fold.old[i]];
            if (fold.core.cut(z) > fold.core.cut(y))
                y = z;
            if (fold.core.cut(y) == fold.core.bound)
                break;
            BucketPlan plan(small, 6, phase + k);
            plan.improve(y, true);
        }
    }
    Spins t = fold.lift(y), x(n);
    for (int i = 0; i < n; ++i)
        x[i] = a[i] * t[index[i]];
    expect(g.cut(x) == base + q.cut(t), "quotient value");
    return x;
}

inline Spins exact_small(const Graph &g) {
    auto a = g.adjacent();
    Spins x(g.n, 1), best = x;
    int score = 0, record = 0;
    for (int q = 1; q < (1 << (g.n - 1)) && record < g.bound; ++q) {
        int k = 0;
        while (!(q & (1 << k)))
            ++k;
        for (auto [j, w] : a[k])
            score += w * x[k] * x[j];
        x[k] = -x[k];
        if (score > record) {
            record = score;
            best = x;
        }
    }
    expect(g.cut(best) == record, "enumeration value");
    return best;
}

// Fix the complement of one ball to the current cut. Collapse this
// complement to vertex zero, so the pin does not require a unary field
// or a special elimination rule. The quotient cut is the exact gain.
inline int region_gain(const Graph &core, const Links &a, Spins &s, int center, int radius) {
    Spins ids(core.n, 0), vertices{center}, depths{0};
    ids[center] = 1;
    for (int u = 0; u < int(vertices.size()); ++u) {
        if (depths[u] >= radius)
            break;
        const int d = depths[u] + 1;
        for (auto [j, w] : a[vertices[u]])
            if (!ids[j]) {
                (void)w;
                vertices.push_back(j);
                ids[j] = int(vertices.size());
                depths.push_back(d);
            }
        if (vertices.size() > 192)
            return 0;
    }
    Graph q{};
    q.n = 1 + int(vertices.size());
    for (int i : vertices)
        for (auto [j, w] : a[i]) {
            if (ids[j] && i > j)
                continue;
            int bond = s[i] * s[j] * w;
            q.weight += bond;
            q.edges.push_back({ids[i], ids[j], bond});
            if (bond > 0)
                q.bound += bond;
        }
    Reduction reduce(q);
    const auto &h = reduce.core;
    Spins z(h.n, 1);
    if (h.n > 0 && h.n <= 12)
        z = exact_small(h);
    else if (h.n > 12) {
        auto links = h.adjacent();
        BucketPlan tab(links, 7, center);
        tab.improve(z, true);
    }
    auto t = reduce.lift(z);
    int gain = q.cut(t);
    if (gain > 0) {
        int prev = core.cut(s);
        for (int i : vertices)
            s[i] *= t[0] * t[ids[i]];
        expect(core.cut(s) == prev + gain, "neighborhood gain");
    }
    return gain;
}

inline bool sweep(const Reduction &r, const Links &a, Spins &s, Witness &out) {
    for (int radius : {2, 3, 4}) {
        for (int i = 0; i < r.core.n; ++i) {
            bool active = false;
            for (auto [j, w] : a[i])
                if (w * s[i] * s[j] > 0) {
                    active = true;
                    break;
                }
            if (active && region_gain(r.core, a, s, i, radius) > 0 && out.submit(r.lift(s)))
                return true;
        }
    }
    return false;
}

inline void polish(const Reduction &r, Witness &result) {
    const Graph &core = r.core;
    const auto links = core.adjacent();
    if (core.n <= 19) {
        result.submit(r.lift(exact_small(core)));
        return;
    }
    vector<BucketPlan> plans;
    int stage = 0;
    Spins best(core.n, 1);
    int record = core.energy(best);
    auto inspect = [&](const Spins &t) {
        const int val = core.energy(t);
        if (val < record) {
            best = t;
            record = val;
            if (result.submit(r.lift(t)))
                return true;
        }
        return false;
    };
    auto cycle = [&](Spins &s, int lo, int num) {
        int prev = core.energy(s);
        for (int k = 0; k < num; ++k) {
            int slot = (lo + k) % (stage ? 5 : 9);
            while (int(plans.size()) <= slot)
                plans.emplace_back(links, 6 + stage, stage * 47 + int(plans.size()));
            plans[slot].improve(s, true);
            int next = core.energy(s);
            expect(next <= prev, "inconsistent block minimization");
            prev = next;
            if (inspect(s))
                return true;
        }
        return false;
    };
    vector<Spins> archive;
    for (int pass = 0; pass < 144; ++pass) {
        if (pass == 64 || pass == 104) {
            ++stage;
            plans.clear();
        }
        Spins s = seed_field(links, pass);
        if (stage && (pass & 3) == 1) {
            // Equal-energy regions can keep the same boundary at many
            // minima. Rotate one deterministic disagreement through the pool.
            s = combine(core, best, archive[pass / 3], archive[pass - 2], pass);
            if (inspect(s))
                return;
        }
        if (cycle(s, pass, 10))
            return;
        if (!archive.empty()) {
            const Spins &prev = archive.back();
            auto merged = combine(core, best, s, prev, pass);
            if (inspect(merged) || cycle(merged, pass + 2, 4))
                return;
            auto refined = combine(core, s, best, merged, pass + 1);
            if (inspect(refined) || cycle(refined, pass + 4, 4))
                return;
            if (core.energy(refined) < core.energy(s))
                s = refined;
        }
        archive.push_back(std::move(s));
        if (pass == 15 || pass == 63 || pass == 143) {
            if (sweep(r, links, best, result))
                return;
            record = core.energy(best);
        }
    }
}

inline void solve(const Graph &g, Witness &result) {
    if (result.submit(Spins(g.n, 1)))
        return;
    Reduction r(g);
    Spins blank(r.core.n, 1);
    r.check(g, blank);
    result.submit(r.lift(blank));
    if (!result.done() && r.core.n)
        polish(r, result);
    std::cerr << "sparse " << r.removed << ' ' << r.merged << ' ' << r.core.n << ' '
              << r.core.edges.size() << ' ' << r.core.bound << '\n';
}
} // namespace sparse
} // namespace pc
