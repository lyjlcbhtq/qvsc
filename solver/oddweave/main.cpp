#include "enumerate.hpp"
#include "frontier.hpp"

namespace market {

struct Stage {
    int width;
    int block;   // thousands of accepted projected nodes per position
    int decode;  // thousands of accepted affine nodes per attempt
};

inline constexpr Stage schedule[] = {
    {19, 4, 0},      {24, 8, 400},    {29, 10, 0},   {33, 14, 0},
    {37, 18, 0},     {40, 25, 2000},  {43, 42, 0},   {46, 59, 0},
    {49, 94, 12000}, {51, 135, 0},    {53, 195, 0},  {55, 265, 46000},
    {57, 385, 0},    {59, 545, 118000}, {60, 720, 0}, {62, 960, 240000},
    {63, 1250, 0},   {65, 1640, 440000},
    {67, 2150, 0},   {69, 2900, 640000}
};

struct Plan {
    int starts, initial, bases, frontiers, list_size, graphs;
    int64_t nodes, extra_pairs;
    bool deep;
};

inline Plan make_plan(int effort) {
    constexpr Plan plans[] = {
        {2,  0,  1,  0,      0, 0,    2200000LL,          0LL, false},
        {6,  1,  2,  1,  24576, 1,  180000000LL,   90000000LL, false},
        {12, 3, 10,  8, 131072, 2, 7800000000LL, 1350000000LL, true},
        {12, 5, 18, 12, 196608, 5, 16600000000LL, 2050000000LL, true}
    };
    Plan plan = plans[effort];
#ifdef ODD_NO_FRONTIER
    plan.frontiers = 0;
#endif
#ifdef ODD_NO_GRAPH
    plan.graphs = 0;
#endif
#ifdef ODD_NO_DEEP
    plan.deep = false;
#endif
#ifdef ODD_NODE_CAP
    static_assert(ODD_NODE_CAP > 0, "node cap must be positive");
    plan.nodes = std::min<int64_t>(plan.nodes, ODD_NODE_CAP);
#endif
    return plan;
}

// Estimate how many full kernel coordinates will still be free after
// splitting. Extra restarts concentrate near the transition from sparse
// to dense witnesses. All choices are deterministic functions of the input.
inline int64_t allowance(const Problem &p, int spare, int effort) {
    if (effort < 3) return 18000000000LL;
    const int effective = p.n - p.m - std::min(spare, 20);
    return effective <= 98 ? 16600000000LL : 9150000000LL;
}

inline int locks(int spare, int n, int index) {
    if (spare < 3 || n < 84) return 0;
    if (spare < 10)
        return index % 3 == 2 ? std::min(4, spare - 2) : 0;
    // In larger dense matrices the increasing cost of projected search
    // eventually dominates the number of lost assignments. Spread the
    // conditional dimensions around the transition. Retain a full kernel
    // periodically. Keep the original first two conditional dimension choices.
    if (n >= 120 && index >= 2) {
        if (index % 11 == 10) return 0;
        const int change = std::clamp((n - 130) / 2, -5, 6);
        constexpr int offsets[] = {0, 2, -3, 2, 0, 4, -1, -5, 1, 3, 0};
        return std::clamp(spare + change + offsets[index % 11], 0, 32);
    }
    // Always include unrestricted kernels. For some of the smaller
    // branches the prefix can be longer than the Gray search limit.
    if ((n <= 92 && index == 0) || index % 5 == 2 || index % 5 == 4)
        return 0;
    constexpr int leave[] = {5, 1, 2, 4, 0, -1, 3, 8, 0, 1};
    const int ceiling = index >= 5 ? 28 : 20;
    return std::clamp(spare - leave[index % 10], 0, ceiling);
}

inline void run_basis(Report &out, int index, int lock, int effort, const Plan &plan) {
    ++out.attempts;
    Mixer random(0x458c197211b40f4dULL + std::uint64_t(index));
    Slice slice(out.p, lock, random, lock > 20);
    out.fixed += lock;
    Affine a = extract(slice.p, index);
    if (a.kernel.empty()) {
        if (std::all_of(a.offset.begin(), a.offset.end(), [](int v) { return v == 0 || v == 1; }))
            slice.submit(out, a.offset);
        return;
    }
    if (effort && a.kernel.size() >= 52) {
        scramble(a.kernel, random, 9 + (index % 3));
        ++out.escapes;
    }
    Basis b(std::move(a.kernel));
    b.lll();
    b.rebuild();
    b.lll();
    b.rebuild();
    refresh(b, a.offset);
    Enumerator engine(b.r);
    const int64_t ceiling = plan.nodes;
    const int regular = int(std::size(schedule)) - 2;
    bool extended = plan.deep && b.r >= 84 && index % 6 == 5;
    int count = !effort ? 2 : regular + (extended ? 2 : 0);
    for (int t = 0; t < count && out.nodes() < ceiling; ++t) {
        const Stage &stage = schedule[t];
        int64_t left = ceiling - out.nodes();
        int per_block = int(std::min<int64_t>(stage.block * 1000, left / b.r));
        if (per_block < 1)
            break;
        bool dual = ((index + t) & 1) != 0;
        engine.tour(b, dual, stage.width, per_block, out);
        if (t >= regular)
            ++out.long_tours;
        if (effort && t == 3 && axial_suffix(b).size() >= 4) {
            // A rare sparse suffix can survive the first randomization.
            // Restart from the current lattice before the expensive tours.
            scramble(b.rows, random, 10);
            b.rebuild();
            b.lll();
            b.rebuild();
            b.lll();
            b.rebuild();
            ++out.escapes;
        }
        left = ceiling - out.nodes();
        if (left < 1)
            break;
        bool finish = left <= 10000000;
        if (stage.decode || finish) {
            int limit = int(std::min<int64_t>(left, std::max(stage.decode * 1000, 10000000)));
            if (!finish)
                limit = std::min(limit, stage.decode * 1000);
#ifdef ODD_TRACE
            std::cerr << "basis " << index << " lock " << lock << " width " << stage.width
                      << " suffix " << axial_suffix(b).size() << " d " << b.d.front()
                      << ',' << b.d[b.r / 2] << ',' << b.d.back()
                      << " reduction " << out.reduction_nodes
                      << " affine " << out.decoding_nodes << '\n';
#endif
            if (engine.decode(b, a.offset, slice, limit, out))
                return;
        }
    }
}

// Search a different lattice when a positive residual remains. For integer
// x the squared distance from (u*x, A*x) to (u/2,...,u/2,b) is
// n*u^2/4 + u^2 sum_j x_j*(x_j-1) + ||A*x-b||_2^2.
// Smaller u can give shorter projected trees but admits nonbinary leaves.
// Check every coordinate explicitly. For binary points the inequality
// m*slack <= (incumbent-1)^2 ensures a strict improvement in L1.
// A wider residual sphere also covers useful points near the axes of
// the L1 ball. At these radii Cauchy-Schwarz no longer guarantees progress.
// The integer output gate compares the original L1 residual in either case.
// For a fractional allowance, scale the radius first. The branch assigns
// fewer bits when aiming for a smaller ball. Trying the opposite policy
// solves a larger fraction of easier conditional problems. Carry every
// improvement back to the global incumbent before choosing the next scale.
inline void graph_search(Report &out, int index, int effort, int64_t global_limit) {
    const Problem &original = out.p;
    if (original.n < 48 || out.best < 2 || out.nodes() >= global_limit) return;
    constexpr int pct[]   = {100,100,100,100, 86,100,100, 60, 95, 100,155,118,140,100,155};
    constexpr int frac[]  = { 85,  0, 45,  0, 85, 45,  0, 85, 65,  74, 74, 69, 80, 76, 70};
    constexpr int ratio[] = {  5,  5, 12,  2, 12,  2, 12, 12,  5,  16, 16,  8, 12,  8, 16};
    const int cfg = index < 15 ? index % 9 : 9 + (index - 15) % 6;
    const int64_t square = (out.best - 1) * (out.best - 1);
    if (square < original.m) return;
    const int64_t wanted = std::max<int64_t>(1, square * pct[cfg] / (100 * original.m));
    int unit = 1;
    while (unit < 48 && ratio[cfg] * unit * unit <= wanted) ++unit;
    const int slack = int(std::min<int64_t>(wanted, ratio[cfg] * unit * unit - 1));
    const int lock = frac[cfg] == 0 ? 0 : residual_locks(original, slack, 1) * frac[cfg] / 100;
    Mixer random(0xf0ea7868f8f32f49ULL + std::uint64_t(index));
    Slice slice(original, lock, random, true);
    const Problem &p = slice.p;
    out.fixed += lock;
    ++out.graphs;
    const int64_t budget = effort == 1 ? 34000000LL : (p.n < 83 ? 96000000LL : 149000000LL);
    const int64_t ceiling = std::min(global_limit, out.nodes() + budget);
    Row order = random.order(p.n);
    Matrix graph(p.n, Row(p.n + p.m));
    for (int r = 0; r < p.n; ++r) {
        int j = order[r];
        graph[r][j] = unit;
        for (int i = 0; i < p.m; ++i)
            graph[r][p.n + i] = p.a[i][j];
    }
    Basis b(std::move(graph));
    b.lll();
    b.rebuild();
    if (index % 2 && p.n >= 64) {
        scramble(b.rows, random, 7);
        b.rebuild();
        b.lll();
        b.rebuild();
    }
    b.lll();
    b.rebuild();
    Enumerator engine(b.r);
    Row offset(b.dim);
    constexpr Stage path[] = {
        {20, 4, 250}, {27, 8, 0}, {33, 13, 1700}, {38, 19, 0},
        {42, 33, 6200}, {46, 59, 0}, {49, 94, 17500},
        {52, 155, 0}, {54, 220, 62000}, {56, 310, 0}, {58, 450, 88000}
    };
    for (int t = 0; t < int(std::size(path)); ++t) {
        const Stage &s = path[t];
        int64_t left = ceiling - out.nodes();
        int limit = int(std::min<int64_t>(s.block * 1000, left / b.r));
        if (limit < 1)
            break;
        engine.tour(b, ((index + t) & 1) != 0, s.width, limit, out);
        left = ceiling - out.nodes();
        if (s.decode || left < 1500000) {
            int cap = int(std::min<int64_t>(left, std::max(250000, s.decode * 1000)));
            if (cap <= 0)
                break;
#ifdef ODD_TRACE
            std::cerr << "graph " << index << " width " << s.width << " unit " << unit
                      << " prefix " << lock << " slack " << slack << " suffix " << axial_suffix(b, p.n, unit).size()
                      << " best " << out.best << '\n';
#endif
            if (engine.graph_decode(b, offset, unit, slack, cap, out, slice))
                break;
        }
    }
}

inline void record_failure(Report &out, const std::overflow_error &error) {
    ++out.failures;
#ifdef ODD_TRACE
    std::cerr << "skip " << error.what() << " nodes " << out.nodes() << '\n';
#else
    (void)error;
#endif
}

inline void solve(Report &out, int effort) {
    Plan plan = make_plan(effort);
    local(out, plan.starts);
    if (out.solved())
        return;
    if (out.p.n <= 16) {
        Row x(out.p.n);
        for (unsigned mask = 0; mask < (1u << out.p.n); ++mask) {
            for (int i = 0; i < out.p.n; ++i)
                x[i] = int((mask >> i) & 1);
            if (out.submit(x))
                return;
        }
        return;
    }

    for (int k = 0; k < plan.initial && !out.solved(); ++k) {
        int groups = out.p.n >= 120 && k % 3 != 1 ? 8 : 4;
        SignMerge(out, k, effort == 1 ? 49152 : 98304).run(groups);
    }

    out.opening = out.best;
    if (out.solved())
        return;
    const int64_t pair_ceiling = out.comparisons + plan.extra_pairs;
    const int spare = effort ? spare_bits(out.p) : 0;
    plan.nodes = std::min(plan.nodes, allowance(out.p, spare, effort));
    int next_pass = 0;
    for (int i = 0; i < plan.bases && !out.solved() && out.nodes() < plan.nodes; ++i) {
        // At full effort first try the original exact route. At effort 1
        // exercise each new path before the smaller node cap can expire.
        int batch = effort == 1 ? i : i - 1;
        if (batch >= 0) {
            const int per_batch = effort == 3 ? 3 : 2;
            for (int k = 0; k < per_batch && next_pass < plan.frontiers &&
                            out.comparisons < pair_ceiling && !out.solved(); ++k) {
                int pass = next_pass++;
                int groups = out.p.n >= 96 && pass % 3 != 1 ? 8 : 4;
                bool wide = pass % 4 != 2;
                int64_t previous = out.best;
                Frontier(out, pass, plan.list_size, wide, pair_ceiling).run(groups);
                out.frontier_gain += previous - out.best;
#ifdef ODD_TRACE
                std::cerr << "frontier " << pass << " groups " << groups
                          << " relaxed " << wide << " pairs " << out.comparisons
                          << " best " << out.best << '\n';
#endif
            }
            const int regular = effort == 1 ? 2 : 3;
            const bool hard = effort == 3 && out.p.n >= 120 && (spare < 10 || out.p.n >= 130);
            const int extra = hard ? ((spare >= 10 && out.p.n < 140) ? 1 : 3) : 0;
            for (int g = 0; g < regular + extra && batch < plan.graphs &&
                            out.nodes() < plan.nodes && !out.solved(); ++g) {
                int64_t saved = out.nodes();
                int64_t previous = out.best;
                try {
                    const int id = g < regular ? 3*batch+g : 15+3*batch+(g-regular);
                    graph_search(out, id, effort, plan.nodes);
                } catch (const std::overflow_error &error) {
                    record_failure(out, error);
                }
                out.graph_nodes += out.nodes() - saved;
                out.graph_gain += previous - out.best;
                if (out.best == previous && g > 0 && g < regular)
                    g = regular - 1;
            }
        }
        if (out.solved() || out.nodes() >= plan.nodes)
            break;
        try {
            run_basis(out, i, locks(spare, out.p.n, i), effort, plan);
        } catch (const std::overflow_error &error) {
            record_failure(out, error);
        }
    }
}

} // namespace market

int main(int argc, char **argv) {
    using namespace market;
    try {
        check(argc <= 2, "usage: solve [0|1|2|3]");
        int effort = 2;
        if (argc == 2) {
            std::string arg(argv[1]);
            check(arg.size() == 1 && arg[0] >= '0' && arg[0] <= '3', "effort");
            effort = arg[0] - '0';
        }
        Problem p = Problem::read();
        Report out{p};
        solve(out, effort);
        out.stats();
        return 0;
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
