#pragma once
#include "model.hpp"
#if !defined(ODD_SCALAR) && (defined(_M_X64) || defined(__SSE2__))
#include <emmintrin.h>
#endif

namespace market {

// A list item represents a sign assignment on one group of columns.
// Different children of a merge always have disjoint support. The original
// passes select half their columns. The later passes may vary this weight.
class SignMerge {
protected:
    struct alignas(16) Item {
        std::array<std::int16_t, 16> y{};
        std::array<std::uint64_t, 4> bits{};
    };
    static_assert(sizeof(Item) == 64, "unexpected list stride");
    using List = vector<Item>;
    Report &out;
    const Problem &p;
    Mixer random;
    Row perm;
    Item shift;
    const int max_list;
    int root_cost = std::numeric_limits<int>::max();

    static int key(const Item &v, const Row &axes, int *weak = nullptr) {
        int k = 0, low = 32768;
        for (int h = 0; h < int(axes.size()); ++h) {
            int x = v.y[axes[h]];
            if (x < 0)
                k |= 1 << h;
            if (weak != nullptr && abs(x) < low) {
                low = abs(x);
                *weak = 1 << h;
            }
        }
        return k;
    }

    static Item combine(const Item &a, const Item &b) {
        Item v;
        for (int j = 0; j < 16; ++j)
            v.y[j] = std::int16_t(a.y[j] + b.y[j]);
        for (int j = 0; j < 3; ++j)
            v.bits[j] = a.bits[j] | b.bits[j];
        return v;
    }

    Item displaced(const Item &a, int direction) const {
        Item r;
        for (int j = 0; j < 16; ++j)
            r.y[j] = std::int16_t(a.y[j] + direction * shift.y[j]);
        return r;
    }

    // The two root objectives for a signed sum s are ||s+c||_1 and
    // ||s-c||_1. Probe the union of both query neighborhoods, without
    // double-charging buckets shared between the two orientations.
    static int probes(const Item &q, const Item *other, const Row &axes, int *codes) {
        const int all = (1 << int(axes.size())) - 1;
        int weak = 0;
        codes[0] = all ^ key(q, axes, &weak);
        codes[1] = codes[0] ^ weak;
        if (!other)
            return 2;
        int count = 2;
        int alt = all ^ key(*other, axes, &weak);
        for (int v : {alt, alt ^ weak})
            if (v != codes[0] && v != codes[1])
                codes[count++] = v;
        return count;
    }

    // Bound concentration on constant rows or highly correlated axes.
    // The integer window depends only on the query ordinal and bucket.
    static void limit_bucket(int &start, int &end, int query, int bucket) {
        constexpr int scan = 384;
        if (end - start > scan) {
            Mixer local_mix(std::uint64_t(query) * 4099 + std::uint64_t(bucket));
            start += local_mix.below(end - start - scan + 1);
            end = start + scan;
        }
    }

    bool prepare_shift() {
        if (p.m > 16)
            return false;
        for (int i = 0; i < p.m; ++i) {
            int c = std::accumulate(p.a[i].begin(), p.a[i].end(), -2 * p.b[i]);
            if (abs(c) > 1)
                return false;
            shift.y[i] = std::int16_t(c);
        }
        return true;
    }

    void emit_result(const Item &best, int predicted_twice) {
        Row x(p.n);
        for (int j = 0; j < p.n; ++j)
            x[j] = int((best.bits[j / 64] >> (j % 64)) & 1);
        out.pair(std::move(x), predicted_twice);
    }

    template<bool final_level, bool subtract = false>
    static int score(const Item &v, const Item &u) {
        // An internal node contains at most 98 columns, with at most
        // 53 signs of either type even in the relaxed 8-group schedule.
        // The squared norm is bounded by 16 * (53*199)^2 < 2^31.
        // At the root use L1, including the odd-row target correction.
#if !defined(ODD_SCALAR) && (defined(_M_X64) || defined(__SSE2__))
        const auto *a = reinterpret_cast<const __m128i *>(v.y.data());
        const auto *b = reinterpret_cast<const __m128i *>(u.y.data());
        __m128i x, y;
        if constexpr (subtract) {
            x = _mm_sub_epi16(_mm_load_si128(a), _mm_load_si128(b));
            y = _mm_sub_epi16(_mm_load_si128(a + 1), _mm_load_si128(b + 1));
        } else {
            x = _mm_add_epi16(_mm_load_si128(a), _mm_load_si128(b));
            y = _mm_add_epi16(_mm_load_si128(a + 1), _mm_load_si128(b + 1));
        }
        __m128i t;
        if constexpr (final_level) {
            x = _mm_max_epi16(x, _mm_sub_epi16(_mm_setzero_si128(), x));
            y = _mm_max_epi16(y, _mm_sub_epi16(_mm_setzero_si128(), y));
            t = _mm_add_epi32(_mm_madd_epi16(x, _mm_set1_epi16(1)),
                              _mm_madd_epi16(y, _mm_set1_epi16(1)));
        } else {
            t = _mm_add_epi32(_mm_madd_epi16(x, x), _mm_madd_epi16(y, y));
        }
        t = _mm_add_epi32(t, _mm_srli_si128(t, 8));
        return _mm_cvtsi128_si32(_mm_add_epi32(t, _mm_srli_si128(t, 4)));
#else
        int t = 0;
        for (int i = 0; i < 16; ++i) {
            int x = subtract ? v.y[i] - u.y[i] : v.y[i] + u.y[i];
            if constexpr (final_level)
                t += abs(x);
            else
                t += x * x;
        }
        return t;
#endif
    }

    List leaf(int lo, int hi) {
        const int size = hi - lo, half = size / 2;
        std::uint64_t all = 1;
        for (int i = 1; i <= half; ++i)
            all = all * std::uint64_t(half + i) / std::uint64_t(i);
        const int count = int(std::min(all, std::uint64_t(max_list)));
        List list;
        list.reserve(count);
        std::uint64_t bits = (1ULL << half) - 1, mask = (1ULL << size) - 1;
        Item zero;
        for (int k = lo; k < hi; ++k)
            for (int i = 0; i < p.m; ++i)
                zero.y[i] = std::int16_t(zero.y[i] - p.a[i][perm[k]]);
        for (int t = 0; t < count; ++t) {
            // Enumerate small leaves exactly, sample large leaves uniformly
            // with replacement by conditioning a bit mask on its weight.
            if (std::uint64_t(count) < all)
                do {
                    bits = random.next() & mask;
                } while (bit_count(bits) != half);
            Item item = zero;
            for (std::uint64_t u = bits; u != 0; u &= u - 1) {
                int j = perm[lo + low_bit(u)];
                item.bits[j / 64] |= 1ULL << (j % 64);
                for (int i = 0; i < p.m; ++i)
                    item.y[i] = std::int16_t(item.y[i] + 2 * p.a[i][j]);
            }
            list.push_back(item);
            if (std::uint64_t(count) == all) {
                std::uint64_t low = bits & (~bits + 1), next = bits + low;
                bits = next | ((bits ^ next) >> (2 + low_bit(low)));
            }
        }
        return list;
    }

    template<bool final_level>
    List merge(List a, List b) {
        if (a.size() < b.size())
            a.swap(b);
        Row axes = random.order(p.m);
        int h = 1;
        while (h < std::min(p.m, 12) && (72 << h) < int(b.size()))
            ++h;
        axes.resize(h);
        int buckets = 1 << h;
        Row first(buckets + 1);
        for (const Item &v : b)
            ++first[1 + key(v, axes)];
        std::partial_sum(first.begin(), first.end(), first.begin());
        Row next = first;
        List indexed(b.size());
        for (const Item &v : b)
            indexed[next[key(v, axes)]++] = v;
        List kept;
        kept.reserve(final_level ? 1u : a.size());
        int best = std::numeric_limits<int>::max();
        Item winner;
        for (int i = 0; i < int(a.size()); ++i) {
            const Item &v = a[i];
            const Item q = final_level ? displaced(v, 1) : v;
            const Item qr = final_level ? displaced(v, -1) : Item{};
            int codes[4];
            int nprobe = probes(q, final_level ? &qr : nullptr, axes, codes);
            int nearest = -1;
            int cost = final_level ? best : std::numeric_limits<int>::max();
            // Opposite signs are likely under cancellation. Probe a second
            // bucket for the query coordinate closest to the sign boundary.
            for (int k = 0; k < nprobe; ++k) {
                int bucket = codes[k];
                int begin = first[bucket], end = first[bucket + 1];
                limit_bucket(begin, end, i, bucket);
                out.comparisons += end - begin;
                for (int j = begin; j < end; ++j) {
                    int value = score<final_level>(q, indexed[j]);
                    if constexpr (final_level)
                        value = std::min(value, score<true>(qr, indexed[j]));
                    if (value < cost) {
                        cost = value;
                        nearest = j;
                    }
                }
            }
            if constexpr (final_level) {
                if (nearest >= 0) {
                    best = cost;
                    winner = combine(v, indexed[nearest]);
                }
            } else {
                if (nearest < 0)
                    nearest = random.below(int(indexed.size()));
                kept.push_back(combine(v, indexed[nearest]));
            }
        }
        if constexpr (final_level) {
            root_cost = best;
            if (best != std::numeric_limits<int>::max())
                kept.push_back(winner);
        }
        return kept;
    }

    List build(int lo, int hi, int groups, bool last) {
        if (groups == 1)
            return leaf(lo, hi);
        int mid = lo + 2 * ((hi - lo) / 4);
        List left = build(lo, mid, groups / 2, false);
        List right = build(mid, hi, groups / 2, false);
        if (last)
            return merge<true>(std::move(left), std::move(right));
        return merge<false>(std::move(left), std::move(right));
    }

public:
    SignMerge(Report &report, int pass, int limit)
        : out(report), p(report.p), random(0x62ed4c013add52f1ULL + std::uint64_t(pass)),
          perm(random.order(p.n)), max_list(limit) {}
    void run(int groups) {
        if (p.n % 2 || p.n < 8 * groups || p.n > 48 * groups || !prepare_shift())
            return;
        List result = build(0, p.n, groups, true);
        if (!result.empty())
            emit_result(result.front(), root_cost);
    }
};

} // namespace market
