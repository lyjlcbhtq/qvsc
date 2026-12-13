#pragma once
#include "slice.hpp"
#include "pruning.hpp"

namespace market {

// Shared Schnorr-Euchner traversal for projected block reduction and
// affine decoding. The two triangular tables are stored by destination
// coordinate. Only the changed suffix of any center is recomputed.
class Enumerator {
    int pitch;
    Reals coeff, sums, length, center, z, used, bound;
    Row step, dirty;

    // Binary64 add and subtract with an exponent that rounds the low
    // part to an integer. Requires the default round-to-nearest mode and
    // no reassociation. The search uses /fp:strict or -fno-fast-math.
    static double round_even(double x) {
        constexpr double bias = 6755399441055744.;
        return (x + bias) - bias;
    }
    void build_block(const Basis &b, int lo, int hi, bool dual) {
        int r = hi - lo;
        for (int i = 0; i < r; ++i) {
            double *line = coeff.data() + pitch * i;
            if (dual) {
                // The reversed dual has GSO matrix J mu^(-T) J and
                // squared lengths 1/d in reverse order. Only invert
                // the unit triangular submatrix required by this block.
                length[i] = 1. / b.d[hi - 1 - i];
                for (int j = i + 1; j < r; ++j) {
                    int u = hi - 1 - j;
                    double x = -b.mu[hi - 1 - i][u];
                    for (int k = i + 1; k < j; ++k)
                        x -= line[k] * b.mu[hi - 1 - k][u];
                    line[j] = x;
                }
            } else {
                length[i] = b.d[lo + i];
                for (int j = i + 1; j < r; ++j)
                    line[j] = b.mu[lo + j][lo + i];
            }
        }
    }

    template<bool homogeneous, class Visit>
    int walk(int r, const Reals &target, double &radius, int cap, Visit visit) {
        int nodes = 0;
        for (int j = 0; j < r; ++j) {
            dirty[j] = r - 1;
            sums[pitch * j + r] = homogeneous ? 0. : target[j];
        }
        int i = r - 1;
        used[r] = 0.;
        center[i] = sums[pitch * i + r];
        z[i] = round_even(center[i]);
        step[i] = z[i] < center[i] ? 1 : -1;
        while (nodes < cap) {
            double v = z[i] - center[i];
            double cost = used[i + 1] + v * v * length[i];
            const double threshold = homogeneous ? bound[i] * radius : bound[i];
            if (cost <= threshold) {
                ++nodes;
                if (i > 0) {
                    used[i] = cost;
                    --i;
                    int h = dirty[i];
                    if (i > 0)
                        dirty[i - 1] = std::max(h, dirty[i - 1]);
                    dirty[i] = i + 1;
                    double *line = sums.data() + i * pitch;
                    const double *m = coeff.data() + i * pitch;
                    double c = line[h + 1];
                    for (int j = h; j > i; --j) {
                        c -= m[j] * z[j];
                        line[j] = c;
                    }
                    center[i] = c;
                    z[i] = round_even(c);
                    step[i] = z[i] < c ? 1 : -1;
                    continue;
                }
                if (visit(cost))
                    break;
            } else if (++i == r)
                break;
            // In a homogeneous block identify z with -z. The first
            // nonzero coordinate encountered can always be positive.
            if (homogeneous && used[i + 1] == 0.) {
                z[i] += 1.;
            } else {
                int s = step[i];
                z[i] += s;
                step[i] = -s + (s < 0 ? 1 : -1);
            }
        }
        return nodes;
    }

    bool block(Basis &b, int lo, int hi, bool dual, int cap, Report &out) {
        const int r = hi - lo;
        build_block(b, lo, hi, dual);
        double radius = .998 * length[0];
        if (r >= 42 && cap >= 24000) {
            // Normalize by the radius containing one pair of opposite
            // vectors in the volume model. A loose leading direction can
            // otherwise consume its whole cap on poor candidates.
            constexpr double pi = 3.14159265358979323846;
            double logdet2 = 0.;
            for (int j = 0; j < r; ++j)
                logdet2 += std::log(length[j]);
            double volume = std::exp((logdet2 + 2. * (std::lgamma(.5 * r + 1.) +
                                            std::log(2.))) / r) / pi;
            radius = std::min(radius, 1.16 * volume);
            // Homogeneous sign symmetry halves the macroscopic work.
            Reals limits = Profile(length, r, radius, 192).plan(2.25 * cap);
            for (int i = 0; i < r; ++i)
                bound[i] = std::min(1., limits[i] / radius);
        } else {
            double intercept = std::clamp(.32 - .0115 * (r - 32), .065, .50);
            for (int i = 0; i < r; ++i) {
                double t = double(r - i) / r;
                bound[i] = r <= 21 ? 1. : std::min(1., intercept + .99 * t);
            }
        }
        Row found;
        auto accept = [&](double cost) {
            if (cost <= 0. || cost >= radius)
                return false;
            bool unit = false;
            for (int i = 0; i < r; ++i)
                unit |= abs(z[i]) == 1.;
            if (unit) {
                found.resize(r);
                for (int i = 0; i < r; ++i)
                    found[dual ? r - 1 - i : i] = rounded(z[i]);
                radius = cost;
            }
            return false;
        };
        out.reduction_nodes += walk<true>(r, {}, radius, cap, accept);
        if (found.empty())
            return false;
        b.insert(lo, found, dual);
        return true;
    }

public:
    explicit Enumerator(int dim)
        : pitch(dim + 1), coeff(dim * pitch), sums(dim * pitch), length(dim), center(dim),
          z(dim), used(pitch), bound(dim), step(dim), dirty(dim) {}

    int tour(Basis &b, bool dual, int width, int per_block, Report &out) {
        int improved = 0;
        for (int i = 0; i + 2 < b.r; ++i) {
            int j = std::min(b.r, i + width);
            int lo = dual ? b.r - j : i, hi = dual ? b.r - i : j;
            if (block(b, lo, hi, dual, per_block, out))
                ++improved;
        }
        b.rebuild();
        b.lll();
        b.rebuild();
        ++out.tours;
        out.pivots += improved;
        return improved;
    }

private:
    template<class Visit>
    bool target_walk(const Basis &b, Target &t, int variables, int unit, int slack,
                     int cap, Report &out, Visit accept) {
        if (cap < 1)
            return false;
        const int64_t before = out.best;
        ++out.decodes;
        build_block(b, 0, b.r, false);
        int tail = int(axial_suffix(b, variables, unit).size());
        out.max_tail = std::max(out.max_tail, tail);
        const int core = b.r - tail;
        // The binary axes may be scaled. Residual axes are NEVER counted
        // as fixed binary variables, even if a coefficient equals unit.
        double u2 = double(unit) * unit;
        double ortho = .25 * variables * u2 + slack - t.radius;
        double frozen = std::max(0., .25 * tail * u2 - ortho);
        double radius = std::max(0., t.radius - frozen);
        double goal = cap * .87 * std::exp2(-.86 * std::min(tail, 23));
        int spent = 0;
        for (int pass = 0; pass < 4; ++pass) {
            if (pass)
                ++out.refinements;
            Reals limits = Profile(b.d, core, radius).plan(std::max(1024., goal));
            for (int i = 0; i < core; ++i)
                bound[i] = limits[i] + frozen;
            for (int i = core; i < b.r; ++i)
                bound[i] = std::min(t.radius + 1.e-6,
                                   std::max(0., (.25 * (b.r - i) + 1.95) * u2 - ortho));
            int visits = walk<false>(b.r, t.center, t.radius, cap - spent, accept);
            out.decoding_nodes += visits;
            spent += visits;
            if (out.best < before || spent >= .66 * cap || core < 5 ||
                limits.back() + 1.e-7 >= radius)
                break;
            // Calibrate the next radius to the *observed* tree. Repeated
            // nodes count against the same deterministic hard budget.
            double scale = double(cap - spent) / std::max(1, visits);
            goal *= std::clamp(scale, 1.65, 1.e6);
        }
        return out.best < before;
    }

    Row get_point(const Basis &b, const Row &offset) const {
        Row c(b.r);
        for (int i = 0; i < b.r; ++i)
            c[i] = rounded(z[i]);
        return b.combine(c, offset);
    }

public:
    bool decode(const Basis &b, Row &offset, const Slice &slice, int cap, Report &out) {
        Target t = refresh(b, offset);
        auto accept = [&](double) {
            Row x = get_point(b, offset);
            for (int v : x)
                if (v != 0 && v != 1)
                    return false;
            return slice.submit(out, x);
        };
        return target_walk(b, t, b.dim, 1, 0, cap, out, accept);
    }

    // In the row lattice [unit I | A^T] decode near [unit/2, ..., unit/2, b].
    // Slack can admit nonbinary points. Only binary points are exported.
    bool graph_decode(const Basis &b, Row &offset, int unit, int slack,
                      int cap, Report &out, const Slice &slice) {
        const Problem &p = slice.p;
        guard(slack >= 0 && slack < 16 * unit * unit, "graph slack");
        const int64_t before = out.best;
        Reals goal(b.dim, .5 * unit);
        for (int i = 0; i < p.m; ++i)
            goal[p.n + i] = p.b[i];
        Target t = recenter(b, offset, goal, .25 * p.n * unit * unit + slack);
        auto accept = [&](double) {
            Row point = get_point(b, offset);
            Row x(p.n);
            for (int j = 0; j < p.n; ++j) {
                if (point[j] != 0 && point[j] != unit)
                    return false;
                x[j] = int(point[j] != 0);
            }
            int64_t squared = 0;
            for (int i = 0; i < p.m; ++i) {
                int64_t sum = p.product(i, x);
                guard(sum == point[p.n + i], "graph image");
                int64_t residual = sum - p.b[i];
                squared += residual * residual;
            }
            if (squared > slack)
                return false;
            // Only the full complement has the one-unit odd-row correction.
            x = slice.restore(x);
            if (out.submit(x))
                return true;
            for (int &v : x)
                v ^= 1;
            out.submit(x);
            return out.best < before;
        };
        return target_walk(b, t, p.n, unit, slack, cap, out, accept);
    }
};

} // namespace market
