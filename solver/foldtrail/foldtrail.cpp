// Foldtrail. Integer neighborhoods for low-autocorrelation binary sequences.
// Compile as C++17. Define FOLDTRAIL_SCALAR for an independent scalar build.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#if !defined(FOLDTRAIL_SCALAR) && (defined(__AVX2__) || defined(_M_AVX2))
#define FOLDTRAIL_VECTOR
#include <immintrin.h>
#endif

namespace labs_search {
using std::int16_t;
using std::uint32_t;
using std::uint64_t;
using Clock = std::chrono::steady_clock;
constexpr int Max = 128;
constexpr int High = 100000000;
using Spins = std::array<int16_t, Max>;

struct Rng {
    uint64_t state;
    uint64_t next() {
        uint64_t x = (state += 0x9e3779b97f4a7c15ULL);
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }
    int below(int n) {
        return static_cast<int>(((next() >> 32) * static_cast<uint32_t>(n)) >> 32);
    }
    int16_t sign() { return (next() >> 63) ? 1 : -1; }
};

int reference(const Spins& a, int n) {
    int energy = 0;
    for (int lag = 1; lag < n; ++lag) {
        int corr = 0;
        for (int i = 0; i + lag < n; ++i) corr += a[i] * a[i + lag];
        energy += corr * corr;
    }
    return energy;
}

int parity(int k) { return 1 - 2 * (k & 1); }

struct Answer {
    int energy = High;
    Spins seq{};
};

// In a folded walk, x[0] = +1 fixes the global sign. Its free spins x[1..r]
// determine x[-i] = (-1)^i x[i]. Only lags 2k need to be stored.
template<bool Fold>
struct Field {
    static constexpr int stride = Fold ? 2 : 1;
    static constexpr int first = Fold ? 1 : 0;
    std::array<int16_t, 3 * Max + 32> padded{};
    Spins corr{};
    Spins delta{};
    const int n;
    const int dim;
    const int lags;
    int energy = 0;

    explicit Field(int size) : n(size), dim(Fold ? n / 2 : n), lags(Fold ? n / 2 : n - 1) {
        if (size < 3 || size > Max || (Fold && !(size & 1)))
            throw std::invalid_argument("field size");
    }
    int16_t* x() { return padded.data() + Max; }
    const int16_t* x() const { return padded.data() + Max; }

    void set(const Spins& genes) {
        int16_t* y = x();
        std::copy_n(genes.begin(), dim, y + first);
        const int16_t* start = y;
        if constexpr (Fold) {
            y[0] = 1;
            for (int i = 1; i <= dim; ++i) y[-i] = int16_t(parity(i) * y[i]);
            start = y - dim;
        }
        energy = 0;
        for (int k = 1; k <= lags; ++k) {
            int c = 0;
            for (int i = 0; i < n - stride * k; ++i)
                c += start[i] * start[i + stride * k];
            corr[k] = int16_t(c);
            energy += c * c;
        }
    }

    Spins genes() const {
        Spins out{};
        std::copy_n(x() + first, dim, out.begin());
        return out;
    }
    Spins sequence() const {
        Spins out{};
        std::copy_n(x() - (Fold ? dim : 0), n, out.begin());
        return out;
    }
    // Change in C at lag stride*k is -2*stride*a. Do not count the edge
    // between the two endpoints being flipped together.
    int incident(int j, int k) const {
        const int16_t* y = x();
        int i = j + first;
        int a = y[i] * (y[i - stride * k] + y[i + stride * k]);
        if constexpr (Fold) if (i == k) a -= parity(i);
        return a;
    }
    int price(int j) const {
        int sum = 0;
        for (int k = 1; k <= lags; ++k) {
            const int a = incident(j, k);
            sum += a * (stride * a - corr[k]);
        }
        return sum;
    }
    void prices() {
#ifdef FOLDTRAIL_VECTOR
        // 32 candidates per pass. The sums fit in signed 16 bits for n <= 128.
        // Even the last masked-off lane is a legal load from zero padding.
        const int16_t* y = x() + first;
        for (int j = 0; j < dim; j += 32) {
            auto a0 = _mm256_setzero_si256(), b0 = a0, a1 = a0, b1 = a0;
            const auto load = [](const int16_t* p) {
                return _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p));
            };
            for (int k = 1; k <= lags; ++k) {
                int d = stride * k;
                auto c = _mm256_set1_epi16(corr[k]);
                auto s0 = _mm256_add_epi16(load(y + j - d), load(y + j + d));
                auto s1 = _mm256_add_epi16(load(y + j + 16 - d), load(y + j + 16 + d));
                a0 = _mm256_add_epi16(a0, _mm256_mullo_epi16(s0, s0));
                b0 = _mm256_add_epi16(b0, _mm256_mullo_epi16(c, s0));
                a1 = _mm256_add_epi16(a1, _mm256_mullo_epi16(s1, s1));
                b1 = _mm256_add_epi16(b1, _mm256_mullo_epi16(c, s1));
            }
            auto store = [&](int offset, __m256i a, __m256i b) {
                if constexpr (Fold) a = _mm256_add_epi16(a, a);
                auto v = _mm256_sub_epi16(a, _mm256_mullo_epi16(load(y + offset), b));
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(delta.data() + offset), v);
            };
            store(j, a0, b0);
            store(j + 16, a1, b1);
        }
        if constexpr (Fold) {
            // Replace A by A - p on the one lag k=i containing the shared edge.
            const int16_t* z = x();
            for (int i = 1; i <= dim; ++i) {
                int p = parity(i);
                int a = p + z[i] * z[3 * i];
                delta[i - 1] = int16_t(delta[i - 1] + p * (corr[i] - 4 * a) + 2);
            }
        }
#else
        for (int j = 0; j < dim; ++j) delta[j] = int16_t(price(j));
#endif
    }
    void flip(int j) {
        int16_t* y = x();
        int i = j + first;
        for (int k = 1; k <= lags; ++k) {
            int a = incident(j, k);
            corr[k] = int16_t(corr[k] - 2 * stride * a);
        }
        y[i] = int16_t(-y[i]);
        if constexpr (Fold) y[-i] = int16_t(-y[-i]);
        energy += 4 * stride * delta[j];
    }
};

// Each walk contributes its best state. Selection is by small tournaments.
// Symmetry-equivalent survivors are collapsed before replacing a parent.
template<bool Fold>
struct Archive {
    static constexpr int Capacity = 48;
    std::array<Answer, Capacity> entries{};
    int used = 0;

    int tournament(Rng& rng, bool prefer_best) const {
        int j = rng.below(used);
        for (int i = 0; i < 3; ++i) {
            int k = rng.below(used);
            if (prefer_best ? entries[k].energy < entries[j].energy
                            : entries[k].energy > entries[j].energy)
                j = k;
        }
        return j;
    }

    void add(Answer a, int d, Rng& rng) {
        if constexpr (Fold) {
            // Alternating sign on the original sequence can fix x[1].
            if (a.seq[0] < 0) for (int i = 0; i < d; i += 2) a.seq[i] = int16_t(-a.seq[i]);
        } else {
            // Fix the first two spins, once per direction, and keep the smaller image.
            Spins canonical{};
            for (int direction = 0; direction <= 1; ++direction) {
                Spins trial{};
                int edge = direction ? d - 1 : 0, step = direction ? -1 : 1;
                for (int i = 0; i < d; ++i)
                    trial[i] = int16_t(a.seq[edge + step * i] * a.seq[edge + step * (i & 1)]);
                if (!direction || trial < canonical) canonical = trial;
            }
            a.seq = canonical;
        }
        for (int i = 0; i < used; ++i)
            if (entries[i].energy == a.energy && entries[i].seq == a.seq) return;
        if (used < Capacity) entries[used++] = a;
        else {
            int slot = tournament(rng, false);
            if (a.energy <= entries[slot].energy || rng.below(12) == 0) entries[slot] = a;
        }
    }

    Spins draw(int d, Rng& rng) const {
        Spins genes{};
        int type = rng.below(10);
        if (used < 6 || type < 3) {
            for (int j = 0; j < d; ++j) genes[j] = rng.sign();
            return genes;
        }
        genes = entries[tournament(rng, true)].seq;
        if (type < 7) {
            auto& partner = entries[tournament(rng, true)].seq;
            int a = rng.below(d), b = rng.below(d);
            if (b < a) std::swap(a, b);
            for (int j = a; j <= b; ++j) genes[j] = partner[j];
        }
        int edits = 1 + rng.below(1 + d / 10);
        for (int j = 0; j < edits; ++j) {
            int i = rng.below(d);
            genes[i] = int16_t(-genes[i]);
        }
        return genes;
    }
};

struct Search {
    int n, target;
    Rng rng;
    Clock::time_point stop;
    uint64_t evals = 0, steps = 0, cap = 0;
    Answer best;
    bool expired = false;
    std::array<uint64_t, Max> keys{};

    Search(int count, int goal, uint64_t seed, Clock::time_point end)
        : n(count), target(goal), rng{seed}, stop(end) {
        for (auto& k : keys) k = rng.next();
    }

    template<bool Fold>
    void walk(Archive<Fold>& pool, const Spins* initial = nullptr) {
        alignas(32) Field<Fold> f(n);
        int d = f.dim;
        f.set(initial ? *initial : pool.draw(d, rng));
        ++evals;
        Answer local{f.energy, f.genes()};
        if (f.energy < best.energy) best = {f.energy, f.sequence()};
        if (best.energy <= target) return;
        if (cap && evals >= cap) { expired = true; return; }
        const int length = (4 + rng.below(5)) * d;
        std::array<int, Max> until{};
        // A short, direct-mapped history of visited states. Collisions evict only.
        std::array<uint64_t, 1024> recent{};
        uint64_t hash = 0;
        for (int j = 0; j < d; ++j) if (local.seq[j] < 0) hash ^= keys[j];
        recent[hash & 1023] = hash | 1;
        int stalled = 0;
        for (int t = 1; t <= length; ++t) {
            f.prices();
            evals += d;
            ++steps;
            int low = High, ties = 0, chosen = -1;
            for (int j = 0; j < d; ++j) {
                int q = f.delta[j];
                if (q > low) continue;
                if (f.energy + (4 * f.stride) * q >= local.energy) {
                    if (until[j] >= t) continue;
                    uint64_t next = hash ^ keys[j];
                    if (recent[next & 1023] == (next | 1)) continue;
                }
                if (q < low) {
                    low = q;
                    chosen = j;
                    ties = 1;
                } else if (!rng.below(++ties)) chosen = j;
            }
            if (chosen < 0) break;
            f.flip(chosen);
            hash ^= keys[chosen];
            recent[hash & 1023] = hash | 1;
            until[chosen] = t + 2 + d / 16 + rng.below(2 + d / 8);
            if (f.energy < local.energy) {
                local = {f.energy, f.genes()};
                stalled = 0;
                if (f.energy < best.energy) {
                    best = {f.energy, f.sequence()};
                    if (best.energy <= target) return;
                }
            } else ++stalled;
            if ((cap && evals >= cap) || (!cap && (steps & 127) == 0 && Clock::now() >= stop)) {
                expired = true;
                return;
            }
            if (stalled >= 2 * d) {
                Spins kick = local.seq;
                for (int j = 0; j < 4; ++j) {
                    int i = rng.below(d);
                    kick[i] = int16_t(-kick[i]);
                }
                f.set(kick);
                ++evals;
                if (f.energy < local.energy) {
                    local = {f.energy, kick};
                    if (f.energy < best.energy) {
                        best = {f.energy, f.sequence()};
                        if (best.energy <= target) return;
                    }
                }
                if (cap && evals >= cap) { expired = true; return; }
                hash = 0;
                for (int j = 0; j < d; ++j) if (kick[j] < 0) hash ^= keys[j];
                recent[hash & 1023] = hash | 1;
                stalled = 0;
                until.fill(0);
            }
        }
        pool.add(local, d, rng);
    }

    void solve(bool skew_only) {
        Archive<false> full;
        Archive<true> folded;
        for (uint64_t round = 0; !expired && best.energy > target; ++round) {
            if (evals && (cap ? evals >= cap : Clock::now() >= stop)) break;
            if (skew_only || ((n & 1) && (round % 4 != 3))) {
                walk(folded);
            } else if ((n & 1) && round % 16 == 3) {
                // Occasionally release symmetry from the best incumbent.
                walk(full, &best.seq);
            } else {
                walk(full);
            }
        }
        if (best.energy != reference(best.seq, n)) throw std::runtime_error("energy mismatch");
    }
};

template<bool Fold>
void check_field(int n, Rng& rng, uint64_t& checks) {
    Field<Fold> f(n);
    Spins base{};
    for (int j = 0; j < f.dim; ++j) base[j] = rng.sign();
    f.set(base);
    for (int i = 0; i < 16; ++i) {
        const auto s = f.sequence();
        if (f.energy != reference(s, n)) throw std::runtime_error("field drift");
        f.prices();
        for (int j = 0; j < f.dim; ++j) {
            auto candidate = s;
            int index = Fold ? f.dim + j + 1 : j;
            candidate[index] = int16_t(-candidate[index]);
            if constexpr (Fold) candidate[f.dim - j - 1] = int16_t(-candidate[f.dim - j - 1]);
            int delta = reference(candidate, n) - f.energy;
            if (delta != 4 * f.stride * f.delta[j] || f.price(j) != f.delta[j])
                throw std::runtime_error("neighborhood mismatch");
            ++checks;
        }
        f.flip(rng.below(f.dim));
    }
}

int selftest() {
    Rng rng{5571};
    uint64_t checks = 0;
    for (int size = 3; size <= Max; ++size) {
        check_field<false>(size, rng, checks);
        if (size & 1) check_field<true>(size, rng, checks);
    }
    std::printf("%llu tested neighbors\n", static_cast<unsigned long long>(checks));
    return 0;
}
} // namespace labs_search

int main(int argc, char** argv) {
    using namespace labs_search;
    auto start = Clock::now();
    try {
        if (argc == 2 && std::strcmp(argv[1], "--check") == 0) return selftest();
        if (argc != 6 && argc != 7)
            throw std::invalid_argument("usage: foldtrail N skew target seed budget_ms [replay_evals]");
        int n = std::stoi(argv[1]), skew = std::stoi(argv[2]), target = std::stoi(argv[3]);
        auto seed = std::stoull(argv[4]);
        int ms = std::stoi(argv[5]);
        if (n < 3 || n > Max || (skew & ~1) || (skew && !(n & 1)) || target < 1 || ms < 1)
            throw std::invalid_argument("bad arguments");
        Search solver(n, target, seed, start + std::chrono::milliseconds(ms));
        if (argc == 7) solver.cap = std::stoull(argv[6]);
        solver.solve(skew != 0);
        if (solver.cap && solver.evals != solver.cap) throw std::runtime_error("invalid replay count");
        for (int i = 0; i < n; ++i) std::putchar(solver.best.seq[i] > 0 ? '+' : '-');
        std::printf(" %d %llu %llu\n", solver.best.energy, static_cast<unsigned long long>(solver.evals),
                    static_cast<unsigned long long>(solver.steps));
        return 0;
    } catch (const std::exception& e) {
        std::fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
