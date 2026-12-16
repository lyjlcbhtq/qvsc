#pragma once
#include "forest.hpp"

namespace prism {

// Unit and low-degree inputs get an indexed list per possible gain. An
// update touches the changed vertex and its neighbours only. High-dynamic-
// range instances use a contiguous scan, avoiding a giant sparse table.
struct Moves {
    const Links &adj;
    Position &p;
    const int n, radius;
    vector<int> at, ring;
    vector<vector<int>> bins;
    int top = -1, head = 0;

    Moves(const Links &a, Position &u, int r, int tenure)
        : adj(a), p(u), n(int(a.size())), radius(r), at(n, -1), ring(tenure, -1),
          bins(r ? 2 * r + 1 : 0) {
        if (r) for (int i = 0; i < n; ++i) add(i);
        else std::fill(at.begin(), at.end(), 0);
    }
    void add(int i) {
        const int b = radius + p.gain[i];
        top = std::max(top, b);
        at[i] = int(bins[b].size());
        bins[b].push_back(i);
    }
    void remove(int i) {
        auto &q = bins[radius + p.gain[i]];
        const int j = q.back();
        at[j] = at[i];
        q[at[i]] = j;
        q.pop_back();
        at[i] = -1;
    }
    template<bool Small> int pick(Stream &seq) {
        if constexpr (Small) {
            while (top >= 0 && bins[top].empty()) --top;
            pc::expect(top >= 0, "no eligible gain bucket");
            return bins[top][seq.index(int(bins[top].size()))];
        } else {
            const int pivot = seq.index(n);
            int who = -1, high = std::numeric_limits<int>::min();
            for (int i = pivot; i < n; ++i) {
                if (p.gain[i] > high && at[i] >= 0) {
                    who = i;
                    high = p.gain[i];
                }
            }
            for (int i = 0; i < pivot; ++i) {
                if (p.gain[i] > high && at[i] >= 0) {
                    who = i;
                    high = p.gain[i];
                }
            }
            pc::expect(who >= 0, "empty eligible set");
            return who;
        }
    }
    template<bool Small> void flip(int i) {
        if constexpr (Small) {
            remove(i);
            p.value += p.gain[i];
            p.gain[i] = -p.gain[i];
            p.x[i] = -p.x[i];
            for (auto [j, w] : adj[i]) {
                const bool active = at[j] >= 0;
                if (active) remove(j);
                p.gain[j] += 2 * w * p.x[i] * p.x[j];
                if (active) add(j);
            }
        } else {
            at[i] = -1;
            p.flip(adj, i);
        }
        int release = i;
        if (!ring.empty()) {
            release = ring[head];
            ring[head] = i;
            if (++head == int(ring.size())) head = 0;
        }
        if (release < 0) return;
        if constexpr (Small) add(release);
        else at[release] = 0;
    }
};

// Limit each walk by both total moves and distance since its best visit.
// Returning to the best signs avoids copying an adjacency list per step.
template<bool Small>
inline void walk(const Graph &g, const Links &adj, Position &p, Stream &seq,
                 int radius, int tenure, int steps, int patience) {
    Moves q(adj, p, Small ? radius : 0, tenure);
    Spins best(p.x);
    int score = p.value, last = 0;
    for (int step = 1; step <= steps && step - last <= patience; ++step) {
        q.flip<Small>(q.pick<Small>(seq));
        if (p.value > score) {
            if (p.value >= g.bound) return;
            best = p.x;
            score = p.value;
            last = step;
        }
    }
    if (p.value < score) p = Position(g, best);
    pc::expect(p.value == score, "tabu score");
}

template<bool Small>
inline void polish(const Graph &g, const Links &adj, Position &p, Stream &seq,
                   int radius, int pairs) {
    Moves q(adj, p, Small ? radius : 0, 0);
    for (;;) {
        int u = q.pick<Small>(seq);
        while (p.gain[u] > 0 && p.value < g.bound) {
            q.flip<Small>(u);
            u = q.pick<Small>(seq);
        }
        if (p.value >= g.bound || pairs-- <= 0) return;
        int gain = 0;
        pc::Edge choice{};
        for (const auto &e : g.edges) {
            const int delta = p.together(e);
            if (delta > gain) {
                choice = e;
                gain = delta;
            }
        }
        if (!gain) return;
        q.flip<Small>(choice.u);
        q.flip<Small>(choice.v);
    }
}
} // namespace prism
