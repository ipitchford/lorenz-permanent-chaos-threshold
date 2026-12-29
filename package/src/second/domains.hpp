#pragma once
#include "flow.hpp"
#include <ctime>
#include <map>
#include <string>
#include <utility>
struct Stats {
    using Pair = std::pair<double, double>;
    std::map<std::string, Pair> vals;
    long leaves = 0, trials = 0;
    void add(std::string k, I x) {
        double a = x.lo(), b = x.hi();
        need(std::isfinite(a) && std::isfinite(b) && a <= b, "bad statistic");
        auto p = vals.emplace(k, Pair(a, b));
        if (!p.second) {
            Pair &v = p.first->second;
            v = {min(v.first, a), max(v.second, b)};
        }
    }
    void print() {
        printf("accepted %ld/%ld, total CPU %.3f seconds\n", leaves, trials,
               double(clock()) / CLOCKS_PER_SEC);
        for (auto &p : vals)
            printf("%s [%.15g, %.15g]\n", p.first.c_str(), p.second.first, p.second.second);
        fflush(stdout);
    }
};
struct Region {
    I a, b, r;
    template <class Fn> void split(Fn test, Stats &st, V weights, int depth = 0) const {
        ++st.trials;
        try {
            test(a, b, r);
            st.leaves++;
            return;
        } catch (Retry &) {
        }
        if (depth > 38) {
            show("a", a);
            show("b", b);
            show("r", r);
            puts("");
            throw std::runtime_error("cover unresolved");
        }
        Region t = *this;
        I *box[] = {&t.a, &t.b, &t.r};
        int j = 0;
        for (int i = 1; i < 3; i++)
            if (box[i]->r * weights[i].c > box[j]->r * weights[j].c)
                j = i;
        I x = *box[j];
        *box[j] = hull(x.lo(), x.c);
        t.split(test, st, weights, depth + 1);
        *box[j] = hull(x.c, x.hi());
        t.split(test, st, weights, depth + 1);
    }
};
#include "hermite.hpp"
I curve(I y, int k = 0) {
    double a = y.lo(), b = y.hi();
    need(a >= -6.125 && b <= 4.875, "spline domain");
    // Test all knot cells meeting this interval, including both at joins.
    int j = max(0, int((a + 6.125) * 32) - 1);
    bool found = false;
    I z;
    for (; j < 352; j++) {
        double l = -6.125 + j / 32., h = l + 1 / 32.;
        if (l > b)
            break;
        if (h < a)
            continue;
        I t = cubic(j, hull(max(a, l), min(b, h)), k);
        z = found ? wide(z, t) : t;
        found = true;
    }
    need(found, "spline cell");
    return z;
}
constexpr double X = 6.10838796, Y = 4.79264157, K = .319816595, M = .5914;
I r0() { return dec(240579); }
Cell strip(I y, I o, I r) {
    return {{curve(y.c) + o.c, y.c, I(r.c) - 1},
            Mat{V{curve(y, 1), 1, 0}, V{1, 0, 0}, V{0, 0, 1}},
            r.c,
            V{0, 0, 1},
            V{pm(y.r), pm(o.r), pm(r.r)}};
}
Cell chart(I s, I u, I r) {
    return {{X + I(s.c) + M * I(u.c), Y - I(s.c) * K + u.c, I(r.c) - 1},
            Mat{V{1, -K, 0}, V{M, 1, 0}, V{0, 0, 1}},
            r.c,
            V{0, 0, 1},
            V{pm(s.r), pm(u.r), pm(r.r)}};
}
V coord(V x) {
    return {(x[0] - M * x[1]) / (1 + I(M) * K), (x[1] + K * x[0]) / (1 + I(M) * K), x[2]};
}
