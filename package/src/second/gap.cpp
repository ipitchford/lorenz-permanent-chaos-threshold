#include "domains.hpp"
struct Jet {
    I x, d;
};
Jet operator+(Jet a, Jet b) { return {a.x + b.x, a.d + b.d}; }
Jet operator*(Jet a, Jet b) { return {a.x * b.x, a.d * b.x + a.x * b.d}; }
Jet operator*(Jet a, I c) { return {a.x * c, a.d * c}; }
Jet operator/(Jet a, Jet b) {
    I x = a.x / b.x;
    return {x, (a.d - b.d * x) / b.x};
}
std::pair<V, V> launch(I r) {
    Jet L{lam(r), 10 / (2 * lam(r) + 11)};
    Jet x[33]{}, y[33]{}, z[33]{};
    x[1] = {1, 0};
    y[1] = x[1] + L * dec(1, 10);
    V p{}, d{};
    I t = 1;
    for (int j = 1; j <= 32; j++) {
        if (j > 1) {
            Jet xy{}, xz{};
            for (int i = 1; i < j; i++) {
                xy = xy + x[i] * y[j - i];
                xz = xz + x[i] * z[j - i];
            }
            x[j] = xz * I(-10) / (L * I(j - 1) * (L * I(j + 1) + Jet{11, 0}));
            y[j] = x[j] * (Jet{1, 0} + L * dec(j, 10));
            z[j] = xy / (L * I(j) + Jet{beta(), 0});
        }
        t = t * .75;
        p = p + V{x[j].x, y[j].x, z[j].x} * t;
        d = d + V{x[j].d, y[j].d, z[j].d} * t;
    }
    V tail{pm(2e-19), pm(2e-19), pm(2e-19)};
    return {p + tail, d + tail};
}
struct Path {
    V x, d;
    I r;
    Path step(bool first) const {
        Cell c{x, Mat{V{}, V{}, d}, r.c, V{0, 0, 1}, V{0, 0, pm(r.r)}};
        auto w = flow<22>(c, !first, 0, .015625, -1);
        need(w.t.lo() > .5, "short hit");
        return {w.center, w.d[2], r};
    }
    V bound() const { return x + d * pm(r.r); }
    Path flip() const { return {{-x[0], -x[1], x[2]}, {-d[0], -d[1], d[2]}, r}; }
};
Path tip(I r) { return Path{launch(r.c).first, launch(r).second, r}.step(true); }
int main() {
    env();
    Stats st;
    for (int j = 0; j < 64; j++) {
        I r = dec(240578) + (I(2 * j + 1) + pm(1)) / 640000;
        Path t = tip(r), q = t.flip(), a = q.step(false);
        V D = coord(a.d), A = coord(a.x - V{X, Y, 0}) + D * pm(r.r), Q = q.bound();
        I gap = D[1] - pm(.001000001) * D[0] - hull(1.89999999, 2.60000001);
        need(gap.lo() > -2.053 && gap.hi() < -1.348 && Q[1].lo() > 6.04797 && Q[1].hi() < 6.04816 &&
                 A[0].mag() < .00075 && A[1].mag() < .00045 &&
                 (t.bound()[0] - curve(t.bound()[1])).mag() < .0015,
             "displacement or tip");
        st.add("D'", gap);
        st.add("q_y", Q[1]);
        st.add("q_x", Q[0]);
        st.add("q'_y", q.d[1]);
        st.add("q'_x", q.d[0]);
        st.add("s", A[0]);
        st.add("u", A[1]);
        st.add("s'", D[0]);
        st.add("u'", D[1]);
        st.add("tip offset", t.bound()[0] - curve(t.bound()[1]));
        st.leaves++;
        st.trials++;
    }
    st.print();
    for (int j : {-1, 0, 1}) {
        I r = dec(240579 + j);
        Path t = tip(r), q = t.flip(), a = q.step(false);
        V A = coord(a.bound() - V{X, Y, 0});
        I gap = A[1] - pm(.00100001) * A[0] - pm(.00000094) - hull(1.8999999, 2.6000001) * dec(j);
        show("r", r);
        show("s", A[0]);
        show("u", A[1]);
        show("D", gap);
        puts("");
        need(!j || (gap * j).hi() < 0, "coarse sign");
    }
    finite_run();
    puts("PASS");
}
