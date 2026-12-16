#pragma once
#include "general.hpp"

namespace prism {
using pc::Graph;
using pc::Spins;
using pc::Links;
using pc::vector;
using lantern::Position;
using lantern::Sample;
using Stream = lantern::vector_detail::Stream;

inline void shuffle(vector<int> &a, Stream &seq) {
    for (int i = int(a.size()); i > 1; --i)
        std::swap(a[i - 1], a[seq.index(i)]);
}

// An edge crossing a flipped set changes the objective by w*x_i*x_j.
// Choices on disconnected components of the disagreement graph are independent.
inline int combine(Position &p, const Spins &guide, const Links &adj, Stream &seq) {
    const int n = int(adj.size()), old = p.value;
    vector<unsigned char> todo(n);
    for (int i = 0; i < n; ++i)
        todo[i] = p.x[i] != guide[i];
    vector<int> q;
    for (int i = 0; i < n; ++i) {
        if (!todo[i]) continue;
        q.assign(1, i);
        todo[i] = 0;
        int delta = 0;
        for (int k = 0; k < int(q.size()); ++k) {
            const int u = q[k];
            for (auto [v, w] : adj[u]) {
                if (todo[v]) {
                    q.push_back(v);
                    todo[v] = 0;
                } else if (p.x[v] == guide[v]) {
                    delta += w * p.x[u] * p.x[v];
                }
            }
        }
        if (delta > 0 || (delta == 0 && seq.index(2)))
            for (int k : q) p.flip(adj, k);
    }
    pc::expect(p.value >= old, "component recombination");
    return p.value - old;
}

struct Forest {
    const Links &adj;
    const int n;
    vector<int> root, mark, stack, parent, edge, color;
    vector<std::array<int, 2>> dp;
    explicit Forest(const Links &a)
        : adj(a), n(int(a.size())), root(n), mark(n), parent(n), edge(n), color(n), dp(n) {
        stack.reserve(n);
    }
    int leader(int i) {
        while (root[i] != i) {
            root[i] = root[root[i]];
            i = root[i];
        }
        return i;
    }
    // Build a maximal induced forest. A vertex is admissible iff no two
    // already admitted neighbours have the same component representative.
    void select(const vector<int> &priority) {
        std::fill(root.begin(), root.end(), -1);
        std::fill(mark.begin(), mark.end(), -1);
        for (int i : priority) {
            bool allow = true;
            for (auto [j, w] : adj[i]) {
                (void)w;
                if (root[j] == -1) continue;
                const int r = leader(j);
                if (mark[r] == i) {
                    allow = false;
                    break;
                }
                mark[r] = i;
            }
            if (!allow) continue;
            root[i] = i;
            for (auto [j, w] : adj[i]) {
                (void)w;
                if (root[j] != -1) root[leader(j)] = i;
            }
        }
    }
    // Exact conditional optimisation on all vertices whose root is set.
    // State 0 retains the spin and state 1 negates it. Vertices outside
    // the forest are fixed. Resolve ties toward the second parent.
    int optimize(Position &p, const Spins &guide) {
        const int old = p.value;
        stack.clear();
        std::fill(parent.begin(), parent.end(), -2);
        for (int i = 0; i < n; ++i) {
            if (root[i] < 0 || parent[i] != -2) continue;
            const int head = int(stack.size());
            stack.push_back(i);
            parent[i] = -1;
            for (int k = head; k < int(stack.size()); ++k) {
                const int u = stack[k];
                dp[u] = {0, 0};
                for (auto [v, w] : adj[u]) {
                    const int c = w * p.x[u] * p.x[v];
                    if (root[v] < 0) {
                        dp[u][1] += c;
                    } else if (v != parent[u]) {
                        pc::expect(parent[v] == -2, "cycle in forest");
                        parent[v] = u;
                        edge[v] = c;
                        stack.push_back(v);
                    }
                }
            }
        }
        int change = 0;
        for (int k = int(stack.size()); k-- > 0;) {
            const int i = stack[k], j = parent[i];
            const int a = dp[i][0], b = dp[i][1];
            if (j == -1) change += std::max(a, b);
            else {
                dp[j][0] += std::max(a, b + edge[i]);
                dp[j][1] += std::max(b, a + edge[i]);
            }
        }
        for (int i : stack) {
            int a = dp[i][0], b = dp[i][1];
            if (parent[i] >= 0) {
                if (color[parent[i]]) a += edge[i];
                else b += edge[i];
            }
            color[i] = a == b ? int(p.x[i] != guide[i]) : int(b > a);
            if (color[i]) p.flip(adj, i);
        }
        pc::expect(change >= 0 && p.value == old + change, "forest gain");
        return change;
    }
};

} // namespace prism
