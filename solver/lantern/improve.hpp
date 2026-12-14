#pragma once
#include "lattice.hpp"

namespace pc {
namespace dense {

// An independent search on the input cut, used when no sign vector is
// found in the integer kernel. Every restart is determined by its ordinal.
// No samples are filtered, no randomness is used and the clock is never read.
class Improve {
    Witness &result;
    const Z &g;
    const int n;
    Spins x, gain, used;
    int score = 0;
    vector<pair<int, Spins>> pool;

    static int distance(const Spins &a, const Spins &b) {
        int d = 0;
        for (int i = 0; i < int(a.size()); ++i)
            d += a[i] != b[i];
        return d;
    }
    void retain(int v, const Spins &a) {
        for (auto it = pool.begin(); it != pool.end(); ++it) {
            int d = distance(a, it->second);
            if (std::min(d, n - d) < std::max(1, n / 8)) {
                if (it->first >= v)
                    return;
                pool.erase(it);
                break;
            }
        }
        auto slot = std::find_if(pool.begin(), pool.end(), [&](const auto &t) { return t.first < v; });
        pool.emplace(slot, v, a);
        if (pool.size() > 24)
            pool.pop_back();
    }
    void setup(const Spins &s) {
        x = s;
        score = result.in.cut(x);
        for (int i = 0; i < n; ++i) {
            int a = 0;
            for (int j = 0; j < n; ++j)
                a += g[i][j] * x[j];
            gain[i] = a * x[i] - g[i][i];
        }
    }
    // gain[j] = x[j] * sum_{i != j} W[j,i]*x[i]. The diagonal
    // shift used for extraction must not enter this move score.
    void flip(int i) {
        int d = gain[i];
        score += d;
        int a = 2 * x[i];
        const auto &row = g[i];
        for (int j = 0; j < n; ++j)
            gain[j] -= a * row[j] * x[j];
        gain[i] = -d;
        x[i] = -x[i];
        ++flips;
    }
    void submit() {
        if (score <= result.value)
            return;
        expect(score == result.in.cut(x), "incremental gain");
        result.submit(x);
    }
    // Traverse a shortest Hamming path modulo a simultaneous sign reversal.
    // Return its best interior point, avoiding a copy of either parent.
    Spins link(const Spins &a, const Spins &b) {
        int d = distance(a, b);
        int s = d <= n / 2 ? 1 : -1;
        d = std::min(d, n - d);
        setup(a);
        Spins child = a;
        int best = std::numeric_limits<int>::min();
        for (int k = 1; k < d && !result.done(); ++k) {
            int i = -1;
            for (int j = 0; j < n; ++j)
                if (x[j] != s * b[j] && (i < 0 || gain[j] > gain[i]))
                    i = j;
            expect(i >= 0, "path length");
            flip(i);
            submit();
            if (4 * k >= d && 4 * k <= 3 * d && score > best) {
                best = score;
                child = x;
            }
        }
        return child;
    }
    Spins initial(int r) {
        if (!r)
            return result.signs;
        int stride = 1 + 2 * (r % std::max(1, n / 2));
        while (std::gcd(stride, n) != 1)
            ++stride;
        int offset = (r * r + 3 * r + 1) % n;
        int k = int(pool.size());
        if (r % 3 == 2 && k > 1) {
            int i = (r / 3) % k, j = (i + 1 + (r / 7) % (k - 1)) % k;
            return link(pool[i].second, pool[j].second);
        }
        if (r % 3 == 1 && k > 0) {
            Spins a = pool[(r / 3) % std::min(6, k)].second;
            const int count = 1 + n * (2 + r % 6) / 24;
            for (int t = 0; t < count; ++t)
                a[(offset + t * stride) % n] *= -1;
            return a;
        }
        Spins a(n, 0), field(n, 0);
        for (int t = 0; t < n; ++t) {
            int j = (offset + t * stride) % n;
            a[j] = field[j] == 0 ? ((t + r) % 2 ? 1 : -1) : -sign(field[j]);
            for (int i = 0; i < n; ++i)
                field[i] += a[j] * g[j][i];
        }
        return a;
    }

    // Alternating maximization of the gain of a simultaneous pair move.
    // Keep the first endpoint fixed while scanning the second, then swap
    // roles. The -2*w*x[i]*x[j] term cancels the double-counted crossing.
    int partner(int i, int time, int ban, int champion) const {
        int pick = -1, best = -n * 2048;
        for (int j = 0; j < n; ++j) {
            if (j == i)
                continue;
            int delta = gain[i] + gain[j] - 2 * g[i][j] * x[i] * x[j];
            if (delta < best)
                continue;
            if (used[j] + ban > time && score + delta <= champion)
                continue;
            if (delta > best || pick < 0 || used[j] < used[pick]) {
                best = delta;
                pick = j;
            }
        }
        expect(pick >= 0, "empty pair neighborhood");
        return pick;
    }

  public:
    int64_t flips = 0;
    Improve(Witness &w, const Z &matrix) : result(w), g(matrix), n(w.in.n), x(n), gain(n), used(n) {}
    void run() {
        for (int r = 0; r < 288 && !result.done(); ++r) {
            Spins start = initial(r);
            const bool pairs = r >= 160;
            if (pairs && (r & 1))
                start[(r + 3) % n] *= -1;
            setup(start);
            submit();
            int champion = score, stale = 0;
            Spins record = x;
            auto inspect = [&]() {
                if (score > champion) {
                    champion = score;
                    record = x;
                    stale = 0;
                    submit();
                }
            };
            std::fill(used.begin(), used.end(), -n);
            for (int t = 0; t < 64 * n && !result.done(); t += pairs ? 2 : 1) {
                const int ban = std::max(2, n * (5 + (t / (2 * n) + 3 * r) % 10) / 100);
                int j = -1, m = -n * 1024;
                for (int i = 0; i < n; ++i) {
                    int d = gain[i];
                    if (d < m)
                        continue;
                    if (used[i] + ban > t && score + d <= champion)
                        continue;
                    if (d > m || j < 0 || used[i] < used[j]) {
                        m = d;
                        j = i;
                    }
                }
                expect(j >= 0, "empty tabu neighborhood");
                if (pairs) {
                    const int second = partner(j, t, ban, champion);
                    j = partner(second, t, ban, champion);
                    flip(second);
                    used[second] = t;
                }
                flip(j);
                used[j] = t;
                stale += pairs ? 2 : 1;
                inspect();
                if (stale > 10 * n) {
                    stale = 0;
                    // Move away from the local basin by rotating a short window.
                    int length = 2 + n / 32;
                    if (pairs)
                        length += (length & 1);
                    for (int u = 0; u < length && !result.done(); ++u) {
                        int i = (j + t + u + r) % n;
                        flip(i);
                        used[i] = t;
                        if (!pairs || (u & 1))
                            inspect();
                    }
                }
            }
            expect(score == result.in.cut(x) && champion == result.in.cut(record), "walk score");
            retain(champion, record);
        }
    }
};
} // namespace dense
} // namespace pc
