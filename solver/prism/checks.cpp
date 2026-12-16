#include "prism.hpp"
namespace {
using namespace prism;
using pc::expect;

Spins draw(Stream &s, int n) {
    Spins x(n);
    for (auto &a : x) a = s.index(2) ? 1 : -1;
    return x;
}
void compare(const Graph &g, const Position &p) {
    const Position q(g, p.x);
    expect(q.gain == p.gain && p.value == q.value, "invalid incremental gain");
}
template<bool Small> void check_moves(const Graph &g, const Links &adj, Position p, Stream &seq) {
    int tenure = seq.index(g.n);
    Moves q(adj, p, Small ? 128 : 0, tenure);
    vector<int> history(g.n, -999);
    for (int i = 0; i < 90; ++i) {
        int a = q.pick<Small>(seq);
        expect(history[a] + tenure < i, "tabu violation");
        for (int j = 0; j < g.n; ++j)
            expect(history[j] + tenure >= i || p.gain[j] <= p.gain[a], "skipped higher gain");
        q.flip<Small>(a);
        history[a] = i;
        compare(g, p);
    }
}
void trial(Stream &seq, int n, int freq) {
    Graph g{n, 10000, 0, {}};
    for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j) {
        if (seq.index(10) >= freq) continue;
        int w = (1 + seq.index(7)) * (seq.index(2) ? 1 : -1);
        g.weight += w;
        g.edges.push_back({i, j, w});
    }
    Links adj = g.adjacent();
    auto x = draw(seq, n), y = draw(seq, n);
    Position original(g, x), a(original), b(original);
    check_moves<true>(g, adj, original, seq);
    check_moves<false>(g, adj, original, seq);
    vector<int> order(g.n);
    std::iota(order.begin(), order.end(), 0);
    shuffle(order, seq);
    Forest f(adj);
    f.select(order);
    f.optimize(a, y);
    compare(g, a);
    combine(b, y, adj, seq);
    compare(g, b);
    Gauge gauge(adj);
    int selected = gauge.select(order);
    Position c(original);
    gauge.optimize(c);
    compare(g, c);
    expect(selected >= 1, "empty gauge");
    int best = -10000, mix = -10000, optimum = -10000;
    for (int mask = 0; mask < (1<<g.n); ++mask) {
        Spins z(x);
        bool valid = true, whole = true, chart = true;
        for (int i = 0; i < g.n; ++i) if (mask & (1<<i)) {
            z[i] *= -1;
            if (f.root[i] < 0) valid = false;
            if (gauge.root[i] < 0) chart = false;
            if (x[i] == y[i]) whole = false;
        }
        for (auto [i, j, w] : g.edges) {
            (void)w;
            if (x[i] != y[i] && x[j] != y[j] && ((x[i] == z[i]) != (x[j] == z[j])))
                whole = false;
        }
        if (valid) best = std::max(best, g.cut(z));
        if (whole) mix = std::max(mix, g.cut(z));
        if (chart) optimum = std::max(optimum, g.cut(z));
    }
    expect(best == a.value && mix == b.value && optimum == c.value, "conditional optima");
    for (int i = 0; i < n; ++i) {
        if (gauge.root[i] < 0) expect(c.x[i] == x[i], "moved outside chart");
        if (f.root[i] < 0) expect(a.x[i] == x[i], "moved outside forest");
        if (x[i] == y[i]) expect(b.x[i] == x[i], "lost agreement");
    }
    for (auto e : g.edges) {
        Position test(original);
        test.flip(adj, e.u);
        test.flip(adj, e.v);
        expect(original.together(e) == test.value - original.value, "two-site gain");
    }
}

void repeat(Stream &seq, int n, int degree, int weight) {
    Graph g{n, 500000000, 0, {}};
    for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j) {
        if (seq.index(n) >= degree) continue;
        int w = (1 + seq.index(weight)) * (seq.index(2) ? 1 : -1);
        g.edges.push_back({i, j, w});
        g.weight += w;
    }
    pc::Witness a(g, pc::Witness::Clock::now()), b(g, pc::Witness::Clock::now());
    Search(g, a).run(36);
    Search(g, b).run(36);
    expect(a.value == b.value && a.signs == b.signs && a.trace.size() == b.trace.size(), "replay");
    expect(a.value == g.cut(a.signs), "certificate");
    for (size_t i = 0; i < a.trace.size(); ++i)
        expect(a.trace[i].second == b.trace[i].second, "replay point");
}
}
int main() {
    Stream seq{0x323EABE7A73ULL};
    for (int i = 0; i < 360; ++i) trial(seq, 2 + i % 10, (i/10) % 11);
    repeat(seq, 179, 6, 1);
    repeat(seq, 191, 9, 300);
    repeat(seq, 210, 160, 1);
    repeat(seq, 222, 0, 1);
    std::cout << "OK: 360 exact comparisons, 64800 queue moves, four paired population checks\n";
}
