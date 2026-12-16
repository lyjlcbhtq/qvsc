// Machine sizing only. This executable cannot accept an external graph.
#include "prism.hpp"

int main(int argc, char **argv) {
    using namespace prism;
    if (argc != 6) return 2;
    const int n = std::stoi(argv[1]), degree = std::stoi(argv[2]);
    const int range = std::stoi(argv[3]), limit = std::stoi(argv[4]);
    Stream data{std::stoull(argv[5])};
    pc::expect(156 < n && n <= 20000 && degree > 0 && degree <= n && range >= 0, "size");
    pc::expect(std::int64_t(n) * degree <= 5000000, "bounded memory");
    Graph g{n, 900000000, 0, {}};
    // A cycle plus a shuffled matching for cubic inputs. Others are
    // independent weighted edges. Keep the degree distribution variable.
    vector<int> mate(n, -1);
    if (degree == 3) {
        pc::expect(n % 2 == 0, "even order");
        vector<int> perm(n);
        std::iota(perm.begin(), perm.end(), 0);
        for (;;) {
            shuffle(perm, data);
            bool good = true;
            for (int i = 0; i < n; i+=2) {
                int j = perm[i], k = perm[i+1];
                mate[j] = k;
                mate[k] = j;
                if (std::abs(j-k) == 1 || std::abs(j-k) == n-1) good = false;
            }
            if (good) break;
        }
    }
    std::int64_t mass = 0;
    for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j) {
        if (degree == 3 ? !(j == i+1 || j-i == n-1 || j == mate[i]) : data.index(n) >= degree)
            continue;
        int w = range == 0 ? 1 : (1 + data.index(range)) * (data.index(2) ? 1 : -1);
        mass += std::abs(w);
        pc::expect(mass < 900000000, "sum of weights");
        g.edges.push_back({i, j, w});
        g.weight += w;
    }
    auto before = pc::Witness::Clock::now();
    pc::Witness out(g, before);
    Search s(g, out);
    s.run(limit);
    double sec = std::chrono::duration<double>(pc::Witness::Clock::now()-before).count();
    pc::expect(g.cut(out.signs) == out.value, "synthetic score drift");
    std::cout << "{\"m\":" << g.edges.size() << ",\"score\":" << out.value
              << ",\"count\":" << out.trace.size() << ",\"full\":" << s.rounds()
              << ",\"sec\":" << sec << ",\"projected\":" << s.rounds() * sec / limit << "}\n";
}
