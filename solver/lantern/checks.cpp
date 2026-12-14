#include "general.hpp"
#include <random>

using pc::expect;
using pc::Graph;
using pc::Spins;
using lantern::Position;
using pc::vector;

int exact(const Graph &g, const Spins &x, const vector<int> &ids) {
    int best = g.cut(x);
    for (int i = 1; i < (1 << int(ids.size())); ++i) {
        auto y = x;
        for (int j = 0; j < int(ids.size()); ++j)
            if (i & (1 << j))
                y[ids[j]] *= -1;
        best = std::max(best, g.cut(y));
    }
    return best;
}

Graph fixture(std::mt19937 &rng, int n, int density) {
    Graph g{n, 1, 0, {}};
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            if (int(rng() % 100) < density) {
                const int w = int(rng() % 17) - 8;
                if (w) {
                    g.edges.push_back({i, j, w});
                    g.weight += w;
                    g.bound += std::max(w, 0);
                }
            }
    return g;
}
int main() {
    try {
        std::mt19937 rng(17017);
        for (int trial = 0; trial < 120; ++trial) {
            const int n = 2 + trial % 11;
            Graph g = fixture(rng, n, (trial * 29) % 101);
            const auto adj = g.adjacent();
            Position p(g, Spins(n, 1));
            for (int move = 0; move < 32; ++move) {
                p.flip(adj, int(rng() % unsigned(n)));
                const Position direct(g, p.x);
                expect(p.gain == direct.gain && p.value == direct.value, "single flip");
            }
            for (const auto &e : g.edges) {
                auto x = p.x;
                x[e.u] *= -1;
                x[e.v] *= -1;
                expect(g.cut(x) == p.value + p.together(e), "coupled flip");
            }
            vector<int> block, all;
            for (int i = 0; i < n; ++i) {
                if (rng() % 3)
                    block.push_back(i);
                all.push_back(i);
            }
            const int optimum = exact(g, p.x, block);
            const int old = p.value;
            const int gain = lantern::repair(p, adj, block);
            expect(gain == optimum - old && p.value == optimum && g.cut(p.x) == optimum, "conditioned optimum");
            expect(Position(g, p.x).gain == p.gain, "block gains");
            pc::Witness out(g, pc::Witness::Clock::now());
            lantern::Search(g, out).run();
            expect(out.value == exact(g, p.x, all), "full optimum");
        }
        std::cout << "120 signed fixtures passed (3840 flips, pairs, blocks, exhaustive optima)\n";
        for (int i = 0; i < 3; ++i) {
            const Graph g = fixture(rng, 17 + 7 * i, 45 + 20 * i);
            pc::Witness a(g, pc::Witness::Clock::now()), b(g, pc::Witness::Clock::now());
            // The target exceeds the sum of positive weights. Force the
            // entire work schedule twice and compare each improvement.
            lantern::Search(g, a).run();
            lantern::Search(g, b).run();
            expect(a.value == g.cut(a.signs) && a.value == b.value && a.signs == b.signs, "repeatability");
            expect(a.trace.size() == b.trace.size(), "improvements");
            for (size_t k = 0; k < a.trace.size(); ++k)
                expect(a.trace[k].second == b.trace[k].second, "path");
        }
        std::cout << "3 repeated full schedules agree\n";
        const Graph g = fixture(rng, 156, 100);
        pc::Witness out(g, pc::Witness::Clock::now());
        lantern::Search(g, out).run();
        const double dt = std::chrono::duration<double>(pc::Witness::Clock::now() - out.epoch).count();
        expect(g.cut(out.signs) == out.value, "156-vertex stress");
        std::cout << "156-vertex unreachable-target stress passed, " << dt << " s\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
