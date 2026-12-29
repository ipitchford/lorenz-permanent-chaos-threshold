#pragma once
#include "../flow.hpp"
#include "spline.hpp"
#include <map>
#include <string>
#include <ctime>
#include <utility>
using std::string;
struct Stats {
    std::map<string, std::pair<double, double>> bounds;
    long cells = 0, trials = 0, skipped = 0;
    void add(const string &k, I x) {
        double l = x.lo(), h = x.hi();
        need(std::isfinite(l) && std::isfinite(h) && l <= h, "bad bound");
        auto p = bounds.emplace(k, std::make_pair(l, h));
        if (!p.second) {
            auto &b = p.first->second;
            b = {min(b.first, l), max(b.second, h)};
        }
    }
    void print() const {
        printf("cells %ld trials %ld outside %ld cpu %.6f\n", cells, trials, skipped,
               double(clock()) / CLOCKS_PER_SEC);
        for (auto &p : bounds)
            printf("%s %.17g %.17g\n", p.first.c_str(), p.second.first, p.second.second);
        fflush(stdout);
    }
};
struct Domain {
    I a, b, r;
    template <class Test> void cover(Test &test, Stats &st, V weights, int depth = 0) const {
        try {
            ++st.trials;
            if (test(a, b, r))
                ++st.cells;
            else
                ++st.skipped;
            return;
        } catch (const Retry &) {
        }
        if (depth >= 48) {
            show("a", a);
            show("b", b);
            show("r", r);
            puts("");
            fflush(stdout);
            throw std::runtime_error("unresolved cover");
        }
        Domain t = *this;
        I *axes[] = {&t.a, &t.b, &t.r};
        int j = 0;
        for (int k = 1; k < 3; ++k)
            if (axes[k]->r * weights[k].c > axes[j]->r * weights[j].c)
                j = k;
        I x = *axes[j];
        *axes[j] = hull(x.lo(), x.c);
        t.cover(test, st, weights, depth + 1);
        *axes[j] = hull(x.c, x.hi());
        t.cover(test, st, weights, depth + 1);
    }
};
// Enclose both possible interpretations of the origin of d.
inline I delta(I r) { return r - wide(I(24.0579), dec(240579)); }
inline I bottom(I r) { return -6.07 - .61 * delta(r); }
inline I top(I r) { return 4.81 + .75 * delta(r); }
inline I c0(I r) { return -.80134 - .055 * delta(r); }
inline I F(V p) { return (p[1] - Y0 + K * (p[0] - X0)) / (1 + I(K) * M); }
inline I U(I r) { return .85 * delta(r) / (1 + I(K) * M); }
inline Shape<I> curve(I y, I r) {
    I d = delta(r), v = y + .601 * d;
    double l = v.lo(), h = v.hi();
    check(l >= -6.25 && h <= 6);
    int j = max(0, int(8 * (l + 6.25)) - 1);
    bool found = false;
    Shape<I> w{};
    for (; j < 98; ++j) {
        double a = -6.25 + j / 8., b = a + .125;
        if (a > h)
            break;
        if (b < l)
            continue;
        auto p = spline(j, hull(max(a, l), min(b, h)), d);
        w = found ? Shape<I>{wide(w.x, p.x), wide(w.y, p.y), wide(w.r, p.r)} : p;
        found = true;
    }
    need(found, "spline cell");
    return w;
}
inline Cell strip(I y, I o, I r) {
    auto g = curve(y, r);
    return {{curve(y.c, r.c).x + o.c, y.c, I(r.c) - 1},
            Mat{V{g.y, 1, 0}, V{1, 0, 0}, V{g.r, 0, 1}},
            r.c,
            V{0, 0, 1},
            V{pm(y.r), pm(o.r), pm(r.r)}};
}
inline V reflect(V a, int sign) { return {sign * a[0], sign * a[1], a[2]}; }
inline I speed(V z) { return beta() * z[2] - z[0] * z[1]; }
inline double graph_low(I y) { return y.lo() < -4 ? .87 : .545; }
inline double input_low(I y) { return y.hi() < -4 ? .869999999 : .544999999; }
inline void source(Cell s) {
    V z = s.range();
    I m = s.d[0][0], v = speed(z);
    check((z[0] - z[1]).lo() > 0 && v.lo() > 10 && v.hi() < 150 && m.lo() > graph_low(z[1]) &&
          m.hi() < 2.4);
}
inline void add_source(Stats &st, Cell s) {
    V z = s.range();
    st.add("start_gap", z[0] - z[1]);
    st.add("start_speed", speed(z));
    st.add("graph_m", s.d[0][0]);
    st.add("graph_slack", s.d[0][0] - graph_low(z[1]));
}
// Each endpoint is the hull over the entire leaf, even when it crosses -4.
inline void image(Stats &st, const Cell &s, const Result &w, int sign, I l, I h, double expansion,
                  double side, bool join = false) {
    V p = reflect(w.x, sign);
    I y = p[1], v = speed(p), gap = p[0] - y;
    check(v.lo() > 10 && gap.lo() > 0 && w.t.lo() > .5);
    if (join)
        check(y.hi() < 3);
    V a = w.d[0] + w.d[1] * l, b = w.d[0] + w.d[1] * h;
    check(a[1].lo() > expansion && b[1].lo() > expansion);
    auto ratio = [&](V d, I q) {
        I den = common(w.bx[0] + q * w.bx[1], d[1] * v);
        check(den.lo() > 0);
        return common(d[0] / d[1], w.slope - (w.residual[0] + q * w.residual[1]) / den);
    };
    I m = wide(ratio(a, l), ratio(b, h));
    check(m.lo() > graph_low(y) && m.hi() < 2.4);
    auto g = curve(y, s.parameters());
    V mid = reflect(w.center, sign);
    I off = mid[0] - curve(mid[1], s.p).x;
    for (int j = 0; j < 3; ++j) {
        I d = sign * (w.d[j][0] - g.y * w.d[j][1]) - g.r * s.dp[j];
        V f = Field{false, s.parameters(), 0}.f(w.x);
        I projected = w.residual[j] + (g.y - w.slope) * w.bx[j] + (f[0] - g.y * f[1]) * s.dp[j];
        d = common(d, -sign * projected / v - g.r * s.dp[j]);
        off = off + d * s.rad[j];
    }
    check(off.mag() < side);
    st.add("offset", off);
    st.add("return_y", y);
    st.add("return_gap", gap);
    st.add("return_speed", v);
    st.add("time", w.t);
    st.add("slope", m);
    st.add("slope_slack", m - graph_low(y));
    st.add("expansion", wide(a[1], b[1]));
    if (join)
        st.add("join", y);
}
constexpr int pieces = 32;
inline I slab(int i) {
    need(i >= 0 && i < pieces, "parameter index");
    return dec(24058, 1000) + dec(683, 1000) * (I(i) + I(.5, .5)) / pieces;
}
inline Cell outgoing(I z, I v, I r) {
    I a = 1 + lam(r.c) / 10;
    return {
        {1 + I(v.c), a + (dec(9, 10) - a) * v.c, z.c},
        Mat{V{0, 0, 1}, V{1, -dec(1, 10) - lam(r) / 10, 0}, V{0, (1 - v) / (2 * lam(r) + 11), 0}},
        r.c,
        V{0, 0, 1},
        V{pm(z.r), pm(v.r), pm(r.r)}};
}
