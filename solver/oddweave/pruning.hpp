#pragma once
#include "model.hpp"

namespace market {

// Choose radii by a continuous model of the *remaining* decoder tree.
// In the plane of two orthogonal directions, the expected number of
// children in a squared-cost interval du is pi/sqrt(d_i d_j) du. Charge
// for each expanded pair and retain a node only if its continuations have
// positive net value. This accounts for future pruning and the actual GSO
// profile. The discrete lattice can give very different counts, so all
// real searches also have a deterministic hard limit.
class Profile {
    const Reals &d;
    const int r;
    const double radius;
    const int grid;
    Reals value, count, bounds;

    double measure(double charge) {
        const double step = radius / grid;
        std::fill(bounds.begin(), bounds.end(), radius);
        // Immediately before the last pair, the shell density is constant.
        double cutoff = 0.;
        for (int j = 0; j <= grid; ++j) {
            value[j] = 1.;
            count[j] = 1. + 2. * std::sqrt(j * step / d[1]);
        }
        for (int s = 4; s <= r; s += 2) {
            int i = s - 1;
            double factor = 3.14159265358979323846 * .5 * step / std::sqrt(d[i] * d[i - 1]);
            double total = 0., work = 0., prev_v = value[0], prev_n = count[0];
            value[0] = count[0] = 0.;
            double cut = radius;
            bool started = false;
            for (int j = 1; j <= grid; ++j) {
                double gain = factor * (prev_v + value[j]);
                total += gain;
                work += factor * (prev_n + count[j]);
                prev_v = value[j];
                prev_n = count[j];
                if (total <= charge && s != r) {
                    value[j] = count[j] = 0.;
                    continue;
                }
                if (!started && s != r) {
                    started = true;
                    cut = step * (j - (total - charge) / gain);
                }
                value[j] = total - charge;
                // The first child of a pair is visited even if no second
                // child is possible. Include it in the traversal estimate.
                double span = std::max(0., j * step - cutoff);
                count[j] = 1. + work + 2. * std::sqrt(span / d[i]);
            }
            if (s == r)
                return count[grid];
            cutoff = std::clamp(cut, cutoff, radius);
            bounds[s] = radius - cutoff;
            if (s + 1 < r)
                bounds[s + 1] = bounds[s];
        }
        // Odd rank leaves a scalar at the top of the ACTIVE interval.
        // d can be a larger decoder buffer or contain an excluded suffix.
        const double scale = std::sqrt(step / d[r - 1]);
        double sum = 1.;
        for (int j = 0; j < grid; ++j) {
            double w = std::sqrt(double(grid - j)) - std::sqrt(double(grid - j - 1));
            sum += w * (count[j] + count[j + 1]) * scale;
        }
        return sum;
    }

public:
    Profile(const Reals &a, int size, double v, int cells = 2048)
        : d(a), r(size), radius(v), grid(cells), value(cells + 1), count(cells + 1),
          bounds(r, v) {}

    Reals plan(double nodes) {
        if (r >= 5 && radius > 1e-10) {
            double low = -170., high = 20.;
            // Use the same integration mesh throughout the price search.
            const int iterations = grid < 512 ? 13 : 20;
            for (int pass = 0; pass < iterations; ++pass) {
                double mid = (low + high) * .5;
                if (measure(std::exp(mid)) > nodes)
                    low = mid;
                else
                    high = mid;
            }
            measure(std::exp(high));
        }
        for (double &v : bounds)
            v += 1.e-6;
        return std::move(bounds);
    }
};

} // namespace market
