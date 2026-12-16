#pragma once
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace pc {
using std::int64_t;
using std::pair;
using std::vector;
using Spins = vector<int>;
struct Edge {
    int u, v, w;
};
using Row = vector<pair<int, int>>;
using Links = vector<Row>;

inline void expect(bool good, const char *error) {
    if (!good)
        throw std::runtime_error(error);
}
inline int sign(int x) {
    return x < 0 ? -1 : 1;
}

struct Graph {
    int n, bound, weight = 0;
    vector<Edge> edges;
    int energy(const Spins &s) const {
        int e = 0;
        for (auto a : edges)
            e += a.w * s[a.u] * s[a.v];
        return e;
    }
    int cut(const Spins &s) const {
        expect(int(s.size()) == n, "witness size");
        for (int x : s)
            expect(x == -1 || x == 1, "spin domain");
        return (weight - energy(s)) / 2;
    }
    int floor() const {
        return weight - 2 * bound;
    }
    Links adjacent() const {
        Links rows(n);
        for (auto a : edges) {
            rows[a.u].push_back({a.v, a.w});
            rows[a.v].push_back({a.u, a.w});
        }
        return rows;
    }
};

inline Graph read_graph() {
    Graph g{};
    int m;
    expect(bool(std::cin >> g.n >> m >> g.bound), "missing n, m, bound");
    expect(g.n > 1 && g.n <= 20000 && m >= 0 && m <= 2000000 && m <= g.n * (g.n - 1) / 2, "graph outside scope");
    expect(g.bound >= 0 && g.bound <= 900000000, "invalid bound");
    int total = 0;
    g.edges.reserve(m);
    vector<int> incident(g.n, 0);
    pair<int, int> last{-1, -1};
    for (int i = 0; i < m; ++i) {
        int x, y, w;
        expect(bool(std::cin >> x >> y >> w), "missing edge");
        expect(1 <= x && x < y && y <= g.n && w != 0 && -100000000 <= w && w <= 100000000, "edge domain");
        expect(last < std::make_pair(x, y), "need strictly sorted edges");
        total += std::abs(w);
        expect(total <= 900000000, "weight range");
        incident[x - 1] += std::abs(w);
        incident[y - 1] += std::abs(w);
        expect(std::max(incident[x - 1], incident[y - 1]) <= 200000000, "degree range");
        last = {x, y};
        g.edges.push_back({x - 1, y - 1, w});
        g.weight += w;
    }
    return g;
}
struct Witness {
    using Clock = std::chrono::steady_clock;
    const Graph &in;
    bool events = false;
    int value = -1;
    Spins signs;
    Clock::time_point epoch;
    vector<pair<double, int>> trace;
    explicit Witness(const Graph &g, Clock::time_point start) : in(g), epoch(start) {}
    bool done() const {
        return value >= in.bound;
    }
    bool submit(const Spins &x) {
        const int c = in.cut(x);
        if (c > value) {
            signs = x;
            value = c;
            trace.push_back({std::chrono::duration<double>(Clock::now() - epoch).count(), c});
            // Emit the full improving witness so the driver can timestamp
            // receipt and recheck every change in this trajectory.
            if (events) {
                std::cout << c << ' ';
                for (int a : signs)
                    std::cout << (a == 1 ? '+' : '-');
                std::cout << std::endl;
            }
        }
        return done();
    }
    void print() const {
        expect(value >= 0 && in.cut(signs) == value, "no witness");
        if (events)
            return;
        for (int x : signs)
            std::cout << (x == 1 ? '+' : '-');
        std::cout << '\n' << value << '\n';
        std::cout.precision(11);
        for (auto [t, c] : trace)
            std::cout << t << ' ' << c << '\n';
    }
};

} // namespace pc
