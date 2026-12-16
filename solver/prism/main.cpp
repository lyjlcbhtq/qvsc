#include "dense.hpp"
#include "sparse.hpp"
#include "prism.hpp"
int main(int argc, char **argv) {
    try {
        const auto start = pc::Witness::Clock::now();
        std::ios::sync_with_stdio(false);
        std::cin.tie(nullptr);
        const pc::Graph g = pc::read_graph();
        pc::Witness result(g, start);
        result.events = argc == 3 && std::string(argv[2]) == "--events";
        pc::expect(argc == 2 || result.events, "use general, sparse or dense [--events]");
        std::string mode = argv[1];
        if (mode == "general") {
            if (g.n <= 156) lantern::Search(g, result).run();
            else prism::Search(g, result).run();
        }
        else if (mode == "sparse")
            pc::sparse::solve(g, result);
        else if (mode == "dense")
            pc::dense::Search(result).run();
        else
            throw std::runtime_error("unknown model");
        result.print();
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
