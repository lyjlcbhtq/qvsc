#pragma once
#include "forest.hpp"

namespace prism {

// Lift two binary assignments to the circle. Softly pull each row beyond
// the field minimizer. The best semicircle cut is found in one sorted sweep.
inline Spins circle(const Graph &g, const Links &adj, Stream &seq, const Spins &a,
                    const Spins &b, vector<int> &order, int sweeps, bool cold) {
    struct V { double x, y; };
    const int n = g.n;
    vector<V> rows(n);
    for (int i = 0; i < n; ++i) {
        const double x = cold ? seq.symmetric() : a[i] + .48 * seq.symmetric();
        const double y = cold ? seq.symmetric() : b[i] + .48 * seq.symmetric();
        const double mag = 1 / std::sqrt(std::max(x*x + y*y, 1e-30));
        rows[i] = {x * mag, y * mag};
    }
    const double relax = .55 + .23 * seq.symmetric();
    for (int t = 0; t < sweeps; ++t) {
        shuffle(order, seq);
        double dist = 0;
        for (int i : order) {
            double x = 0, y = 0;
            for (auto [j, w] : adj[i]) {
                x -= w * rows[j].x;
                y -= w * rows[j].y;
            }
            const double length2 = x*x + y*y;
            if (length2 < 1e-24) continue;
            const double factor = (1 + relax) / std::sqrt(length2);
            x = factor*x - relax*rows[i].x;
            y = factor*y - relax*rows[i].y;
            const double mag = 1 / std::sqrt(x*x + y*y);
            x *= mag;
            y *= mag;
            dist += 1 - x*rows[i].x - y*rows[i].y;
            rows[i] = {x, y};
        }
        if (dist < 1e-8) break;
    }
    vector<std::pair<double,int>> turns;
    turns.reserve(n);
    Spins result(n);
    for (int i = 0; i < n; ++i) {
        const double x = rows[i].x, y = rows[i].y;
        result[i] = (x == 0 ? y : x) < 0 ? -1 : 1;
        turns.emplace_back(x == 0 ? std::numeric_limits<double>::infinity() : y / x, i);
    }
    std::sort(turns.begin(), turns.end());
    Position p(g, result);
    int best = p.value, take = 0;
    for (int i = 0; i < n; ++i) {
        p.flip(adj, turns[i].second);
        if (p.value > best) {
            best = p.value;
            take = i+1;
        }
    }
    for (int i = 0; i < take; ++i) result[turns[i].second] *= -1;
    pc::expect(g.cut(result) == best, "semicircle");
    return result;
}

struct Cooling {
    double scale = 0;
    vector<double> noise;
    explicit Cooling(const Links &adj) : noise(16384) {
        for (int i = 0; i < int(noise.size()); ++i)
            noise[i] = -std::log((i + 0.5) / int(noise.size()));
        for (const auto &row : adj) {
            double t = 0;
            for (auto [v, w] : row) {
                (void)v;
                t += double(w) * w;
            }
            scale += std::sqrt(t);
        }
        scale = std::max(.01, scale / int(adj.size()));
    }
    // The same fixed stream drives all restarts, exchanges and moves.
    // Keep its starting state independent of instance labels and the clock.
    void run(const Graph &g, const Links &adj, Position &p, Stream &seq, vector<int> &order,
             double heat, int count) const {
        double temp = scale * heat;
        const double factor = std::pow(.028 / heat, 1.0 / count);
        Spins best = p.x;
        int score = p.value;
        for (int t = 0; t < count; ++t) {
            if ((t & 15) == 0) shuffle(order, seq);
            const int pivot = seq.index(g.n);
            for (int k = 0, j = pivot; k < g.n; ++k, j = j+1 == g.n ? 0 : j+1) {
                const int i = order[j];
                const int gain = p.gain[i];
                if (gain > 0 || (gain == 0 ? (seq.next() & 4) != 0 :
                    -gain < temp * noise[seq.next() >> 50])) {
                    p.flip(adj, i);
                    if (p.value >= g.bound) return;
                }
            }
            if (p.value > score) {
                best = p.x;
                score = p.value;
            }
            temp *= factor;
        }
        if (p.value < score) p = Position(g, best);
        pc::expect(p.value == score, "cooling score");
    }
};
} // namespace prism
