#pragma once
#include "improve.hpp"

namespace pc {
namespace dense {

struct Search {
    Witness &result;
    const int n;
    const Z g;
    int tours = 0, rank = 0;
    int64_t blocks = 0, leaves = 0, visits = 0, beams = 0;
    int bestnorm = 1000000000, closest = 1000000000;
    Spins incumbent;
    explicit Search(Witness &w) : result(w), n(w.in.n), g(gram(w.in)) {
        expect(w.in.floor() * 2 + n * g[0][0] == 0, "inconsistent Wishart bound");
    }
    // A projected estimate never certifies success. Test the original
    // integer equations and the weighted cut of the full sign vector.
    bool accept(const Spins &x) {
        ++leaves;
        int64_t val = 0;
        for (int c : x) {
            expect(c % 2 != 0, "outside odd coset");
            val += int64_t(c) * c;
            if (val >= bestnorm)
                return false;
        }
        bestnorm = int(val);
        incumbent = x;
        if (bestnorm == n) {
            expect(kernel(g, x), "invalid Gram witness");
            return result.submit(x);
        }
        return false;
    }
    bool scan(const Basis &b) {
        for (const auto &x : b.vectors)
            if ((x[0] & 1) && accept(x))
                return true;
        return false;
    }
    // Volume-limited projected enumeration. For the unrestricted integer
    // lattice of equal-parity vectors, defer the one parity equation until
    // its leading odd pivot. In either case the first nonzero coefficient
    // can be fixed positive by global sign symmetry.
    bool ball(const Basis &b, const Spins &p, double volume, int cap, const V &profile = {}) {
        int r = b.rank, pivot = 0;
        const bool uniform = p.empty();
        if (uniform) {
            while (pivot < r && !(b.vectors[pivot][0] & 1))
                ++pivot;
            expect(pivot < r, "missing odd pivot");
        }
        V radii(r);
        double logdet = 0.;
        for (int j = r - 1; j >= 0; --j) {
            logdet += .5 * std::log(b.d[j]) + (uniform ? 0. : std::log(2.));
            double h = r - j;
            double logvol = .5 * h * std::log(std::acos(-1.)) - std::lgamma(1. + .5 * h);
            double threshold = profile.empty() ? std::exp(2 * (std::log(volume) + logdet - logvol) / h)
                                               : profile[j] + volume;
            radii[j] = 1e-5 + std::min(double(n), threshold);
        }
        Spins z(r);
        int nodes = 0;
        auto rec = [&](auto &self, int i, double cost, bool nz, int pc) -> bool {
            if (i < 0)
                return accept(image(b.vectors, z));
            if (nodes >= cap)
                return false;
            ++nodes;
            closest = std::min(closest, i);
            double c = 0.;
            for (int j = i + 1; j < r; ++j)
                c -= b.mu[j][i] * z[j];
            int gap = (!uniform || i == pivot) ? 2 : 1;
            int parity_bit = uniform ? int(i == pivot && !pc) : p[i];
            int h = parity_bit + gap * nearest((c - parity_bit) / gap);
            int sg = (h < c ? gap : -gap);
            for (int k = 0; nodes < cap; ++k) {
                int v = h + (k % 2 ? (k + 1) / 2 : -k / 2) * sg;
                double next = cost + (v - c) * (v - c) * b.d[i];
                if (next > radii[i])
                    break;
                if (!nz && v < 0)
                    continue;
                z[i] = v;
                int flag = pc ^ (v & b.vectors[i][0] & 1);
                if (self(self, i - 1, next, nz || v != 0, flag))
                    return true;
            }
            return false;
        };
        bool hit = rec(rec, r - 1, 0., false, 0);
        visits += nodes;
        return hit;
    }
    // Keep several possible tails of a nearest-plane rounding. Paths are
    // ordered by the squared norm already forced in the orthogonal tail.
    bool beam(const Basis &b, const Spins &p, int width, V &profile) {
        struct Path {
            double cost;
            int parent, last;
            bool operator<(const Path &x) const {
                if (cost != x.cost)
                    return cost < x.cost;
                if (parent != x.parent)
                    return parent < x.parent;
                return last < x.last;
            }
        };
        const int r = b.rank;
        V costs(width);
        vector<std::int16_t> from(size_t(width) * r), to(from.size());
        int active = 1;
        vector<Path> out;
        out.reserve(2 * width);
        for (int i = r - 1; i >= 0; --i) {
            out.clear();
            for (int k = 0; k < active; ++k) {
                auto z = &from[size_t(k) * r];
                double c = 0.;
                for (int j = i + 1; j < r; ++j)
                    c -= b.mu[j][i] * z[j];
                int h = p[i] + 2 * nearest((c - p[i]) * .5);
                for (int v : {h, h + (h < c ? 2 : -2)}) {
                    if (v < 0 && costs[k] == 0.)
                        continue;
                    double spent = costs[k] + (v - c) * (v - c) * b.d[i];
                    out.push_back({spent, k, v});
                }
            }
            beams += active;
            active = std::min(width, int(out.size()));
            if (active == 0)
                return false;
            if (active < int(out.size()))
                std::nth_element(out.begin(), out.begin() + active, out.end());
            // Fix tie order across standard libraries.
            std::sort(out.begin(), out.begin() + active);
            for (int k = 0; k < active; ++k) {
                Path t = out[k];
                costs[k] = t.cost;
                auto x = &from[size_t(t.parent) * r];
                auto y = &to[size_t(k) * r];
                std::copy(x + i + 1, x + r, y + i + 1);
                expect(abs(t.last) < 32768, "beam multiplier");
                y[i] = std::int16_t(t.last);
            }
            from.swap(to);
            profile[i] = active == width ? costs[active - 1] : n;
            if (i == 0) {
                Spins z(from.begin(), from.begin() + r);
                return accept(image(b.vectors, z));
            }
        }
        return false;
    }
    bool round(int index) {
        Spins order(n);
        std::iota(order.begin(), order.end(), 0);
        if (index > 0) {
            int a = 2 * index + 1;
            while (std::gcd(a, n) != 1)
                ++a;
            for (int i = 0; i < n; ++i)
                order[i] = (a * i + 17 * index) % n;
        }
        Z rows = extract(g, order, 32);
        rank = int(rows.size());
        if (rank != n - g[0][0])
            return false;
        Basis basis(std::move(rows));
        Spins p = parity(basis);
        if (p.empty())
            return false;
        if (ball(basis, p, 5000., 250000))
            return true;
        bool uniform = g[0][0] * 3 >= n;
        if (uniform) {
            basis = Basis(uniform_lattice(basis, p));
            basis.lll();
            if (scan(basis))
                return true;
        }
        Reduce red(basis);
        int max_tours = uniform ? (n <= 180 ? 6 : 18) : (n <= 180 ? 8 : 14);
        for (int t = 1; t <= max_tours; ++t) {
            int beta = n <= 180 ? 26 : (t <= 5 ? 27 : 31);
            int added = red.tour(beta, 30000);
            ++tours;
            blocks += red.total;
            red.total = 0;
            if (uniform && scan(basis))
                return true;
            if (!added || t == max_tours || (t % 3 == 0 && t >= 3)) {
                p = uniform ? Spins{} : parity(basis);
                if (!uniform && p.empty())
                    return false;
                if (uniform) {
                    if (ball(basis, p, t < 10 ? 80000. : 250000., t < 10 ? 3500000 : 12000000))
                        return true;
                } else {
                    V profile(rank);
                    const int width = n < 200 || t > 6 ? 8192 : 2048;
                    if (beam(basis, p, width, profile))
                        return true;
                    if ((n < 200 || t >= 6) && ball(basis, p, 1., t < 7 ? 6000000 : 12000000, profile))
                        return true;
                }
                if (!added)
                    break;
            }
        }
        return false;
    }
    void run() {
        result.submit(Spins(n, 1));
        // A fresh pivot order is useful when the null dimension is moderate.
        int max_rounds = n <= 180 || (n <= 256 && g[0][0] * 3 >= n) ? 9 : (n <= 256 ? 3 : 1);
        for (int index = 0; index < max_rounds && !result.done(); ++index) {
            try {
                round(index);
            } catch (const std::overflow_error &err) {
                std::cerr << "numerical_limit(" << err.what() << ") ";
            }
        }
        if (!result.done() && !incumbent.empty()) {
            Spins s = incumbent;
            for (int &x : s)
                x = sign(x);
            result.submit(s);
        }
        Improve improve(result, g);
        if (!result.done())
            improve.run();
        std::cerr << "dense " << g[0][0] << ' ' << rank << ' ' << tours << ' ' << blocks << ' '
                  << visits << ' ' << beams << ' ' << leaves << ' ' << bestnorm << ' ' << closest << ' '
                  << improve.flips << '\n';
    }
};
} // namespace dense
} // namespace pc
