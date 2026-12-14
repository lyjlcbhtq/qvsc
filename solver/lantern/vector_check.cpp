// Standalone synthetic tests. No files or standard input are read.
#include "common.hpp"
#include "vector.hpp"

namespace {
pc::Graph synthetic(int n, int density, bool planted) {
    pc::Graph g{};
    g.n = n;
    std::uint32_t mix = 47;
    auto draw = [&]() { return mix = mix * 1664525u + 1013904223u; };
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j) {
            if (int((draw() >> 8) % 100) >= density)
                continue;
            const bool positive = planted ? (i % 2 != j % 2) : (draw() >> 31) != 0;
            const int w = (positive ? 1 : -1) * int(1 + (draw() >> 12) % 256);
            g.edges.push_back({i, j, w});
            g.weight += w;
            g.bound += std::max(w, 0);
        }
    return g;
}

using Batch = std::vector<pc::Spins>;
Batch run(const pc::Graph &g, int round) {
    Batch cuts;
    lantern::vector_sweep(g, round, [&](const pc::Spins &x) {
        pc::expect(g.cut(x) <= g.bound && x.front() == 1, "invalid output");
        pc::expect(std::find(cuts.begin(), cuts.end(), x) == cuts.end(), "duplicate");
        cuts.push_back(x);
        return false;
    });
    pc::expect(!cuts.empty() && cuts.size() <= 40, "wrong output count");
    return cuts;
}

void check(const pc::Graph &g, int round, bool exact) {
    const auto a = run(g, round);
    pc::expect(a == run(g, round), "inconsistent rerun");
    if (exact)
        pc::expect(g.cut(a.front()) == g.bound, "missed known simple optimum");
    for (std::size_t stop : {std::size_t(1), a.size() / 2 + 1, a.size()}) {
        std::size_t count = 0;
        lantern::vector_sweep(g, round, [&](const pc::Spins &x) {
            pc::expect(count < stop && a[count] == x, "callback after stop or changed prefix");
            return ++count == stop;
        });
        pc::expect(count == stop, "missing callback");
    }
    lantern::vector_detail::Stream stream{211};
    Batch seen;
    int prior = std::numeric_limits<int>::max();
    auto check_order = [&](const pc::Spins &x) {
        const int score = g.cut(x);
        pc::expect(prior >= score, "rotation score ordering");
        prior = score;
        return false;
    };
    lantern::vector_detail::batch<4>(g, g.adjacent(), stream, 0.2, seen, check_order);
}
} // namespace

int main() {
    check(synthetic(2, 0, false), 0, true);
    check(pc::Graph{2, 0, -256, {{0, 1, -256}}}, 1, true);
    check(pc::Graph{2, 256, 256, {{0, 1, 256}}}, 2, true);
    check(pc::Graph{3, 2, 3, {{0, 1, 1}, {0, 2, 1}, {1, 2, 1}}}, 3, true);
    check(synthetic(31, 7, true), 4, true);
    check(synthetic(156, 100, true), 5, true);
    check(synthetic(156, 6, false), 6, false);
    const auto dense = synthetic(156, 100, false);
    check(dense, 7, false);
    pc::expect(run(dense, 0) != run(dense, 1), "unchanged rounds");
    std::vector<double> times;
    int calls = 0;
    for (int round = 0; round < 9; ++round) {
        const auto begin = std::chrono::steady_clock::now();
        lantern::vector_sweep(dense, round, [&](const pc::Spins &) {
            ++calls;
            return false;
        });
        const auto elapsed = std::chrono::steady_clock::now() - begin;
        times.push_back(std::chrono::duration<double, std::milli>(elapsed).count());
    }
    std::sort(times.begin(), times.end());
    std::cout << "PASS 8 synthetic graphs, dense n=156 m=" << dense.edges.size()
              << " calls/round=" << calls / 9.0 << " median_ms=" << times[4]
              << " max_ms=" << times.back() << '\n';
}
