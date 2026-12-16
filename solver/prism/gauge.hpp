#pragma once
#include "forest.hpp"

namespace prism {

// Integral min-cut, with an explicit path stack for tall residual graphs.
struct Flow {
    struct Arc { int to, rev, cap; };
    const int n;
    vector<vector<Arc>> adj;
    vector<int> depth, ptr, q, path;
    explicit Flow(int size) : n(size), adj(n), depth(n), ptr(n) {
        q.reserve(n);
        path.reserve(n);
    }
    void edge(int i, int j, int cap, int rev = 0) {
        const int a = int(adj[i].size()), b = int(adj[j].size());
        adj[i].push_back({j, b, cap});
        adj[j].push_back({i, a, rev});
    }
    bool levels(int s, int t) {
        std::fill(depth.begin(), depth.end(), -1);
        q.assign(1, s);
        depth[s] = 0;
        for (int k = 0; k < int(q.size()); ++k) {
            const int u = q[k];
            for (auto a : adj[u]) if (a.cap > 0 && depth[a.to] < 0) {
                q.push_back(a.to);
                depth[a.to] = depth[u]+1;
            }
        }
        return depth[t] >= 0;
    }
    int cut(int s, int t) {
        int total = 0;
        while (levels(s, t)) {
            std::fill(ptr.begin(), ptr.end(), 0);
            int u = s;
            path.clear();
            for (;;) {
                if (u == t) {
                    int first = -1, delta = std::numeric_limits<int>::max();
                    for (int k = 0; k < int(path.size()); ++k) {
                        int v = path[k], w = adj[v][ptr[v]].cap;
                        if (w < delta) {
                            first = k;
                            delta = w;
                        }
                    }
                    pc::expect(first >= 0 && delta > 0, "empty augment");
                    for (int v : path) {
                        auto &a = adj[v][ptr[v]];
                        adj[a.to][a.rev].cap += delta;
                        a.cap -= delta;
                    }
                    total += delta;
                    u = path[first];
                    path.resize(first);
                    continue;
                }
                int &at = ptr[u];
                while (at < int(adj[u].size())) {
                    const auto &a = adj[u][at];
                    if (a.cap && depth[a.to] == depth[u]+1) break;
                    ++at;
                }
                if (at == int(adj[u].size())) {
                    depth[u] = -1;
                    if (u == s) break;
                    u = path.back();
                    path.pop_back();
                } else {
                    path.push_back(u);
                    u = adj[u][at].to;
                }
            }
        }
        return total;
    }
};

// A cycle is allowed whenever all preferred edge products on it multiply
// to +1. The accepted set need not be a forest or a bipartite graph.
struct Gauge {
    const Links &adj;
    const int n;
    vector<int> root, phase, need, seen, touched;
    explicit Gauge(const Links &a)
        : adj(a), n(int(adj.size())), root(n), phase(n), need(n), seen(n) {}
    int find(int i) {
        int v = i, s = 1;
        while (v != root[v]) {
            s *= phase[v];
            v = root[v];
        }
        while (v != i) {
            const int j = root[i];
            root[i] = v;
            const int old = phase[i];
            phase[i] = s;
            s *= old;
            i = j;
        }
        return v;
    }
    int select(const vector<int> &order) {
        std::fill(root.begin(), root.end(), -1);
        std::fill(seen.begin(), seen.end(), -1);
        int count = 0;
        for (int i : order) {
            touched.clear();
            bool ok = true;
            for (auto [j, w] : adj[i]) if (root[j] != -1) {
                const int r = find(j), wanted = -pc::sign(w)*phase[j];
                if (seen[r] == i) {
                    if (need[r] != wanted) {
                        ok = false;
                        break;
                    }
                } else {
                    seen[r] = i;
                    need[r] = wanted;
                    touched.push_back(r);
                }
            }
            if (!ok) continue;
            ++count;
            root[i] = i;
            phase[i] = 1;
            for (int j : touched) {
                phase[j] = need[j];
                root[j] = i;
            }
        }
        for (int i = 0; i < n; ++i) if (root[i] != -1) find(i);
        return count;
    }
    int optimize(Position &p) const {
        Flow f(n+2);
        const int s = n, t = n+1;
        int before = 0;
        for (int i = 0; i < n; ++i) if (root[i] != -1) {
            int field = 0;
            for (auto [j, w] : adj[i]) {
                if (root[j] < 0) field += w * phase[i] * p.x[j];
                else if (j > i) {
                    pc::expect(phase[i]*phase[j] == -pc::sign(w), "gauge inconsistency");
                    f.edge(i, j, std::abs(w), std::abs(w));
                    if (p.x[i]*phase[i] != p.x[j]*phase[j]) before += std::abs(w);
                }
            }
            if (field > 0) f.edge(i, t, field);
            if (field < 0) f.edge(s, i, -field);
            if (field * phase[i] * p.x[i] > 0) before += std::abs(field);
        }
        const int old = p.value, expected = before - f.cut(s, t);
        for (int i = 0; i < n; ++i) if (root[i] >= 0) {
            const int after = f.depth[i] < 0 ? -phase[i] : phase[i];
            if (p.x[i] != after) p.flip(adj, i);
        }
        pc::expect(expected >= 0 && p.value == old + expected, "cut certificate");
        return expected;
    }
};

} // namespace prism
