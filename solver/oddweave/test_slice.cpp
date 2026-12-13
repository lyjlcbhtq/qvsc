#include "slice.hpp"
#include <sstream>

using namespace market;

int main() {
    Mixer rng(960402);
    int checks = 0;
    for (int m = 10; m <= 15; ++m) {
        for (int width : {50, 100, 200}) {
            const int n = (m - 1) * 10;
            Problem p{m,n,Matrix(m,Row(n)),Row(m)};
            for (int i = 0; i < m; ++i) {
                for (int &a : p.a[i]) a = rng.below(width);
                p.b[i] = std::accumulate(p.a[i].begin(), p.a[i].end(), 0)/2;
            }
            int previous = 0;
            for (int q : {1,2,5,10,20,40,80,160,320,640,1280}) {
                int k = residual_locks(p,q,3);
                check(k >= previous && k <= 92 && k <= n-60, "sizing");
                previous = k;
            }
            for (int k : {0, 1, 9, 20, 27, n-60}) {
                Mixer again = rng;
                Slice a(p,k,rng,true), copy(p,k,again,true);
                check(a.order == copy.order && a.bits == copy.bits && a.p.b == copy.p.b, "repeat");
                if (k) {
                    Row index = a.order;
                    std::sort(index.begin(), index.end());
                    for (int j=0; j<n; ++j) check(index[j] == j, "index");
                    check(k == n-a.p.n, "dimension");
                }
                for (int t=0; t<50; ++t) {
                    Row x(n-k);
                    for (int &v : x) v = rng.below(2);
                    Row full = a.restore(x);
                    for (int j=0; j<k; ++j)
                        check(full[a.order[j]] == a.bits[a.order[j]], "prefix changed");
                    for (int i=0; i<m; ++i)
                        check(a.p.product(i,x)-a.p.b[i] == p.product(i,full)-p.b[i], "wrong image");
                    check(p.residual(full) == a.p.residual(x), "L1");
                    ++checks;
                }
            }
        }
    }
    std::cout << "PASS restored residual vectors " << checks << '\n';
}
