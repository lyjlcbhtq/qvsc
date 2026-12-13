#pragma once
#include "merge.hpp"

namespace market {

// A group stores exactly one orientation of each sampled sign vector.
// Two groups can be joined either with equal orientation or with the
// entire right group complemented. The other two choices are global
// complements and need not occupy list entries.
class Frontier final : private SignMerge {
    using Word = std::uint64_t;
    using Support = std::array<Word, 3>;
    struct Group {
        List list;
        Support mask{};
    };

    // Select globally by norm rather than taking one partner per query.
    // Buffer up to 2K index triples. The costly 64-byte records for winners
    // are materialized only once. The tie order is total on distinct pairs.
    struct Hit {
        int norm, left, packed_right;
        bool operator<(const Hit &b) const {
            if (norm != b.norm)
                return norm < b.norm;
            if (left != b.left)
                return left < b.left;
            return packed_right < b.packed_right;
        }
    };
    struct Winners {
        int size, threshold;
        vector<Hit> buffer;
        explicit Winners(int keep)
            : size(keep), threshold(std::numeric_limits<int>::max()) {
            buffer.reserve(2 * size);
        }
        void partition() {
            if (int(buffer.size()) <= size)
                return;
            auto pos = buffer.begin() + (size - 1);
            std::nth_element(buffer.begin(), pos, buffer.end());
            threshold = pos->norm;
            buffer.resize(size);
        }
        void add(int norm, int left, int right, bool reverse) {
            if (norm >= threshold)
                return;
            buffer.push_back({norm, left, 2 * right + int(reverse)});
            if (int(buffer.size()) == 2 * size)
                partition();
        }
        void finish() {
            partition();
            // nth_element does not prescribe a permutation of the winners.
            std::sort(buffer.begin(), buffer.end());
        }
    };

    Word choose[49][49]{};
    const bool relaxed;
    const int64_t deadline_pairs;

    Group make_leaf(int lo, int hi) {
        const int width = hi - lo;
        guard(width >= 8 && width <= 48, "frontier leaf width");
        // Complement-symmetric weights including the two nearest weights
        // for odd widths. Fix the first bit to zero, then index subsets of
        // the remaining width-1 columns by their binomial ranks.
        const int low = width / 2 - int(relaxed && width % 2 == 0);
        const int high = width - low;
        Word total = 0;
        for (int w = low; w <= high; ++w)
            total += choose[width - 1][w];
        const int count = int(std::min(total, Word(max_list)));
        Group result;
        result.list.reserve(count);
        Item zero;
        for (int i = lo; i < hi; ++i) {
            int j = perm[i];
            result.mask[j / 64] |= Word(1) << (j % 64);
            for (int k = 0; k < p.m; ++k)
                zero.y[k] = std::int16_t(zero.y[k] - p.a[k][j]);
        }
        // A coprime step traverses each possible rank exactly once.
        // If the list is truncated, its sampled ranks still do not repeat.
        Word rank = random.next() % total;
        Word step = random.next() % total;
        while (std::gcd(step, total) != Word(1))
            ++step;
        for (int i = 0; i < count; ++i) {
            Word ordinal = rank;
            rank += step;
            if (rank >= total)
                rank -= total;
            int weight = low;
            while (weight < high && ordinal >= choose[width - 1][weight]) {
                ordinal -= choose[width - 1][weight];
                ++weight;
            }
            Item value = zero;
            for (int t = width - 1; t >= 1 && weight; --t) {
                Word absent = choose[t - 1][weight];
                if (ordinal < absent)
                    continue;
                ordinal -= absent;
                --weight;
                int j = perm[lo + t];
                value.bits[j / 64] |= Word(1) << (j % 64);
                for (int k = 0; k < p.m; ++k)
                    value.y[k] = std::int16_t(value.y[k] + 2 * p.a[k][j]);
            }
            guard(weight == 0 && ordinal == 0, "subset rank");
            result.list.push_back(value);
        }
        return result;
    }

    static Item joined(const Item &a, const Item &b, const Support &right, bool reverse) {
        if (!reverse)
            return combine(a, b);
        Item v;
        for (int h = 0; h < 16; ++h)
            v.y[h] = std::int16_t(a.y[h] - b.y[h]);
        for (int j = 0; j < 3; ++j)
            v.bits[j] = a.bits[j] | (right[j] ^ b.bits[j]);
        return v;
    }

    template<bool root, bool reverse>
    void inspect(const Item &q, [[maybe_unused]] const Item &qr, int i, const List &indexed,
                 int begin, int end, [[maybe_unused]] Winners &kept,
                 [[maybe_unused]] Hit &winner) {
        if (out.comparisons >= deadline_pairs)
            return;
        end = begin + int(std::min<int64_t>(end - begin, deadline_pairs - out.comparisons));
        out.comparisons += end - begin;
        for (int j = begin; j < end; ++j) {
            const Item &right = indexed[j];
            if constexpr (root) {
                // The root examines all four global/relative orientations.
                int cost = std::min(score<true, reverse>(q, right),
                                    score<true, reverse>(qr, right));
                if (cost < winner.norm)
                    winner = {cost, i, 2 * j + int(reverse)};
            } else {
                kept.add(score<false, reverse>(q, right), i, j, reverse);
            }
        }
    }

    template<bool root>
    Group join(Group a, Group b) {
        if (a.list.empty() || b.list.empty() || out.comparisons >= deadline_pairs)
            return {};
        if (a.list.size() < b.list.size())
            std::swap(a, b);
        Group result;
        for (int k = 0; k < 3; ++k) {
            guard(!(a.mask[k] & b.mask[k]), "overlapping groups");
            result.mask[k] = a.mask[k] | b.mask[k];
        }
        Row axes = random.order(p.m);
        int h = 1;
        const int load = b.list.size() < 16384 ? 112 : 80;
        while (h < std::min(p.m, 12) && (load << h) < int(b.list.size()))
            ++h;
        axes.resize(h);
        const int buckets = 1 << h;
        Row start(buckets + 1);
        for (const auto &item : b.list)
            ++start[1 + key(item, axes)];
        std::partial_sum(start.begin(), start.end(), start.begin());
        Row next = start;
        List indexed(b.list.size());
        for (const auto &item : b.list)
            indexed[next[key(item, axes)]++] = item;
        List().swap(b.list);
        Winners kept(root ? 1 : max_list);
        Hit winner{std::numeric_limits<int>::max(), 0, 0};
        for (int i = 0; i < int(a.list.size()) && out.comparisons < deadline_pairs; ++i) {
            const auto &item = a.list[i];
            const Item q = root ? displaced(item, 1) : item;
            const Item qr = root ? displaced(item, -1) : Item{};
            int codes[4];
            int nprobe = probes(q, root ? &qr : nullptr, axes, codes);
            for (int j = 0; j < nprobe; ++j) {
                int plus = codes[j], minus = plus ^ (buckets - 1);
                int begin = start[plus], end = start[plus + 1];
                limit_bucket(begin, end, i, plus);
                inspect<root, false>(q, qr, i, indexed, begin, end, kept, winner);
                begin = start[minus];
                end = start[minus + 1];
                limit_bucket(begin, end, i, minus);
                inspect<root, true>(q, qr, i, indexed, begin, end, kept, winner);
            }
            if constexpr (root)
                if (winner.norm == 0)
                    break;
        }
        if constexpr (root) {
            if (winner.norm < std::numeric_limits<int>::max()) {
                const auto &x = a.list[winner.left];
                const auto &y = indexed[winner.packed_right / 2];
                Item best = joined(x, y, b.mask, (winner.packed_right & 1) != 0);
                emit_result(best, winner.norm);
            }
        } else if (out.comparisons < deadline_pairs) {
            kept.finish();
            result.list.reserve(kept.buffer.size());
            for (const Hit &v : kept.buffer) {
                const auto &x = a.list[v.left];
                const auto &y = indexed[v.packed_right / 2];
                result.list.push_back(joined(x, y, b.mask, (v.packed_right & 1) != 0));
            }
        }
        return result;
    }

    Group subtree(int lo, int hi, int groups) {
        if (out.comparisons >= deadline_pairs)
            return {};
        if (groups == 1)
            return make_leaf(lo, hi);
        int mid = (lo + hi) / 2;
        Group a = subtree(lo, mid, groups / 2);
        Group b = subtree(mid, hi, groups / 2);
        return join<false>(std::move(a), std::move(b));
    }
public:
    Frontier(Report &owner, int pass, int limit, bool wide, int64_t pair_ceiling)
        : SignMerge(owner, 1009 + pass, limit), relaxed(wide), deadline_pairs(pair_ceiling) {
        guard(limit > 0 && limit <= 196608, "frontier memory bound");
        choose[0][0] = 1;
        for (int i = 1; i <= 48; ++i) {
            choose[i][0] = 1;
            for (int j = 1; j <= i; ++j)
                choose[i][j] = choose[i - 1][j - 1] + choose[i - 1][j];
        }
    }

    void run(int groups) {
        if ((groups != 4 && groups != 8) || p.n < groups * 8 || p.n > groups * 48 ||
            out.comparisons >= deadline_pairs || !prepare_shift())
            return;
        ++out.frontiers;
        Group a = subtree(0, p.n / 2, groups / 2);
        Group b = subtree(p.n / 2, p.n, groups / 2);
        join<true>(std::move(a), std::move(b));
    }
};

} // namespace market
