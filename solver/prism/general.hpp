#pragma once
#include "common.hpp"
#include "vector.hpp"

namespace lantern {
using pc::Graph;
using pc::Spins;
using pc::vector;

struct Position {
    Spins x;
    vector<int> gain;
    int value;
    Position(const Graph &g, const Spins &start) : x(start), gain(g.n), value(g.cut(x)) {
        for (auto [i, j, w] : g.edges) {
            const int h = w * x[i] * x[j];
            gain[i] += h;
            gain[j] += h;
        }
    }
    void flip(const pc::Links &adj, int i) {
        value += gain[i];
        gain[i] = -gain[i];
        x[i] = -x[i];
        for (auto [j, w] : adj[i])
            gain[j] += 2 * w * x[i] * x[j];
    }
    int together(pc::Edge e) const {
        return gain[e.u] + gain[e.v] - 2 * e.w * x[e.u] * x[e.v];
    }
};

// Exact best extension when spins outside B stay fixed. The initial gains
// include the external field. Only internal edges have to be updated while
// walking the subsequence of increasing binary reflected Gray codes.
inline int repair(Position &p, const pc::Links &adj, const vector<int> &block) {
    constexpr int capacity = 16;
    const int k = int(block.size());
    pc::expect(k <= capacity, "block too large");
    int d[capacity]{}, x[capacity]{}, w[capacity][capacity]{};
    vector<int> label(p.x.size(), -1);
    for (int a = 0; a < k; ++a) {
        const int i = block[a];
        pc::expect(i >= 0 && i < int(p.x.size()) && label[i] < 0, "bad block index");
        d[a] = p.gain[i];
        x[a] = p.x[i];
        label[i] = a;
    }
    for (int a = 0; a < k; ++a)
        for (auto [i, cost] : adj[block[a]])
            if (label[i] >= 0)
                w[a][label[i]] = cost;
    int best = 0, delta = 0, mask = 0;
    for (int step = 1; step < (1 << k); ++step) {
        int a = 0;
        while (!(step & (1 << a)))
            ++a;
        delta += d[a];
        d[a] = -d[a];
        x[a] = -x[a];
        for (int b = 0; b < k; ++b)
            d[b] += 2 * w[a][b] * x[a] * x[b];
        if (delta > best) {
            best = delta;
            mask = step ^ (step >> 1);
        }
    }
    for (int a = 0; a < k; ++a)
        if (mask & (1 << a))
            p.flip(adj, block[a]);
    return best;
}

struct Sample {
    Spins x;
    int value;
};
inline int difference(const Spins &x, const Spins &y) {
    int d = 0;
    for (int i = 0; i < int(x.size()); ++i)
        d += x[i] != y[i];
    return d;
}
inline Spins align(const Spins &x, Spins y) {
    if (difference(x, y) * 2 > int(x.size()))
        for (int &v : y)
            v = -v;
    return y;
}

struct Search {
    const Graph &g;
    pc::Witness &out;
    const pc::Links adj;
    const int n;
    vector<Sample> elite;

    Search(const Graph &input, pc::Witness &witness)
        : g(input), out(witness), adj(g.adjacent()), n(g.n) {}

    bool observe(const Position &p) {
        if (p.value > out.value) {
            pc::expect(g.cut(p.x) == p.value, "incremental score drift");
            out.submit(p.x);
        }
        return out.done();
    }
    void remember(const Position &p) {
        // Treat opposite labelings identically. Compete locally with the
        // closest near-duplicate before competing globally on score.
        int closest = std::max(1, n / 24), slot = -1;
        for (int k = 0; k < int(elite.size()); ++k) {
            const int d = difference(p.x, elite[k].x);
            if (std::min(d, n - d) < closest) {
                slot = k;
                closest = std::min(d, n - d);
            }
        }
        if (slot >= 0) {
            if (p.value <= elite[slot].value)
                return;
            elite.erase(elite.begin() + slot);
        }
        const auto i = std::find_if(elite.begin(), elite.end(),
                                    [&](const Sample &s) { return s.value < p.value; });
        elite.insert(i, {p.x, p.value});
        if (elite.size() > 20)
            elite.pop_back();
    }
    bool settle(Position &p) {
        while (!observe(p)) {
            const int a = int(std::max_element(p.gain.begin(), p.gain.end()) - p.gain.begin());
            if (p.gain[a] > 0) {
                p.flip(adj, a);
                continue;
            }
            // With no improving singles, a non-edge cannot improve either.
            int best = 0, u = -1, v = -1;
            for (const auto &edge : g.edges) {
                const int add = p.together(edge);
                if (add > best) {
                    best = add;
                    u = edge.u;
                    v = edge.v;
                }
            }
            if (best == 0) {
                remember(p);
                return false;
            }
            p.flip(adj, u);
            p.flip(adj, v);
        }
        return true;
    }
    // Traverse the disagreement set in greedy order. Keep the strongest
    // interior cut, not the higher parent, so that the path can change basin.
    void bridge(Position &p, const Spins &guide) {
        const Spins dst = align(p.x, guide);
        int moves = difference(p.x, dst);
        if (moves < 2)
            return;
        Position best = p;
        best.value = std::numeric_limits<int>::min();
        while (--moves) {
            int a = -1;
            for (int i = 0; i < n; ++i)
                if (p.x[i] != dst[i] && (a < 0 || p.gain[i] > p.gain[a]))
                    a = i;
            p.flip(adj, a);
            if (p.value > best.value)
                best = p;
        }
        p = std::move(best);
    }
    // The iteration index rotates tie-breaking, tabu tenure and kick size.
    // All moves are determined by the graph and counters, never by the clock.
    bool walk(Position &p, int phase) {
        vector<int> expiry(n);
        int cursor = (phase * 47) % n;
        const int scale = std::max(1, n / 10);
        const int tenure = 3 + (phase * 7) % scale;
        // Start the walk on the far side of a forced perturbation. The pool
        // still retains the unperturbed local optimum.
        const int kick = (phase % 4 == 0) ? 0 : 1 + (phase * 5) % (1 + n / 6);
        for (int k = 0; k < kick; ++k) {
            cursor = (cursor + 1 + (phase + k * 23) % n) % n;
            p.flip(adj, cursor);
        }
        if (observe(p))
            return true;
        Position best = p;
        for (int t = 1; t <= 16 * n; ++t) {
            int a = -1, any = cursor;
            for (int k = 0, i = cursor; k < n; ++k, i = i + 1 == n ? 0 : i + 1) {
                if (expiry[i] < expiry[any])
                    any = i;
                if (expiry[i] > t && p.gain[i] + p.value <= out.value)
                    continue;
                if (a < 0 || p.gain[i] > p.gain[a])
                    a = i;
            }
            if (a < 0)
                a = any;
            p.flip(adj, a);
            expiry[a] = t + tenure + (t * 17 + phase * 3 + a) % (scale + 1);
            cursor = (a + 1 + t * 13) % n;
            if (p.value > best.value)
                best = p;
            if (observe(p))
                return true;
        }
        p = std::move(best);
        return settle(p);
    }
    vector<int> choose(const Position &p, const Spins &guide, int phase) const {
        // Half the time prioritize disagreements. Select a weak pivot, then
        // prefer neighbors with a strong pair gain, then other weak spins.
        const auto y = align(p.x, guide);
        vector<int> ids(n);
        std::iota(ids.begin(), ids.end(), 0);
        std::rotate(ids.begin(), ids.begin() + (phase * 37 % n), ids.end());
        auto disputed = [&](int i) { return phase % 2 && p.x[i] != y[i]; };
        std::stable_sort(ids.begin(), ids.end(), [&](int i, int j) {
            if (disputed(i) != disputed(j))
                return disputed(i);
            return p.gain[i] > p.gain[j];
        });
        const int anchor = ids[(phase * 11) % std::min(n, 1 + n / 3)];
        vector<int> key = p.gain;
        if (phase % 3 != 0)
            for (auto [j, cost] : adj[anchor])
                key[j] -= 2 * cost * p.x[j] * p.x[anchor];
        std::stable_sort(ids.begin(), ids.end(), [&](int i, int j) {
            if ((i == anchor) != (j == anchor))
                return i == anchor;
            if (disputed(i) != disputed(j))
                return disputed(i);
            return key[i] > key[j];
        });
        ids.resize(std::min(16, n));
        return ids;
    }
    void run() {
        Position start(g, Spins(n, 1));
        if (settle(start))
            return;
        if (n <= 16) {
            vector<int> all(n);
            std::iota(all.begin(), all.end(), 0);
            repair(start, adj, all);
            observe(start);
            return;
        }
        for (int round = 0; round < 128; ++round) {
            vector_sweep(g, round, [&](const Spins &x) {
                Position p(g, x);
                return settle(p);
            });
            if (out.done())
                return;
            for (int trial = 0; trial < 8; ++trial) {
                const int phase = round * 8 + trial;
                const int count = int(elite.size());
                const int first = trial % 4 == 0 ? 0 : (phase * 29 + round) % count;
                const int second = (first + 1 + (phase * 13) % std::max(1, count - 1)) % count;
                Position p(g, elite[first].x);
                const Spins guide = elite[second].x;
                if (trial % 2)
                    bridge(p, guide);
                if (observe(p) || walk(p, phase))
                    return;
                if (trial % 4 < 2) {
                    // Alternate the best incumbent and the end of a walk.
                    if (trial % 4 == 0)
                        p = Position(g, out.signs);
                    repair(p, adj, choose(p, guide, 4 * round + 2 * (trial / 4) + trial % 2));
                    if (settle(p))
                        return;
                }
            }
        }
    }
};
} // namespace lantern
