#include "domains.hpp"
V from(V x) { return coord(x - V{X, Y, 0}); }
struct Bounds {
    V enclosure{};
    bool empty = true;
    void add(V w) {
        if (empty) {
            enclosure = w;
            empty = false;
        } else
            for (int i = 0; i < 3; i++)
                enclosure[i] = wide(enclosure[i], w[i]);
    }
};
void graph(bool small) {
    double a = small ? .00075000001 : .0020000001, b = small ? .00045000001 : .0050000001;
    I slope = pm(small ? .00100000001 : .010000001);
    Stats st;
    Bounds S, U, P;
    auto verify = [&](I s, I u, I r) {
        Cell c = chart(s, u, r);
        auto w = flow(c, true, 0, .03125, -1);
        V A = coord(w.d[0]), B = coord(w.d[1]), C = coord(w.d[2]);
        I L = B[1] - slope * B[0];
        I g = (slope * A[0] - A[1]) / L;
        check(g.mag() < slope.r && L.lo() > (small ? 1.02774 : 1.019) &&
              L.hi() < (small ? 1.03093 : 1.039));
        if (small) {
            check(A[0].lo() > -.00118 && A[0].hi() < .00137 && A[1].mag() < .000848);
            check(B[0].lo() > -.00261 && B[0].hi() < .00214);
            check(C[0].lo() > .07728 && C[0].hi() < .08800 && C[1].lo() > -.07047 &&
                  C[1].hi() < -.06261);
            check(w.t.lo() > .67715 && w.t.hi() < .67720);
        }
        S.add(A);
        U.add(B);
        P.add(C);
        st.add("time", w.t);
        st.add("normal", L);
    };
    Region{pm(a), pm(b), R()}.split(verify, st, {.58, 1, .45});
    V A = S.enclosure, B = U.enclosure, C = P.enclosure;
    I L = B[1] - slope * B[0];
    V E = from(flow<24>(chart(0, 0, r0()), true, 0, .015625, -1).x);
    show("S0", E[0]);
    show("U0", E[1]);
    puts("");
    I ss = E[0] + A[0] * pm(a) + B[0] * pm(b) + C[0] * pm(.0001000001);
    I uu = E[1] + A[1] * pm(a) + C[1] * pm(.0001000001) + B[1] * b;
    I g = (slope * A[0] - A[1]) / L;
    st.add("S", ss);
    st.add("U positive face", uu);
    I neg = E[1] + A[1] * pm(a) + C[1] * pm(.0001000001) - B[1] * b;
    st.add("U negative face", neg);
    st.add("gs", g);
    st.add("L total", L);
    st.add("tangent", A[0] + B[0] * slope);
    for (auto t : {A, B, C}) {
        show("S_j", t[0]);
        show("U_j", t[1]);
        puts("");
    }
    if (small) {
        I lower = (1.9 + slope * C[0] - C[1]) / L, upper = (2.6 + slope * C[0] - C[1]) / L;
        st.add("lower g_r", lower);
        st.add("upper g_r", upper);
        I G = (E[1] + slope * E[0]) / (L - 1);
        st.add("g0 abs bound", pm(G.mag()));
        I fixed = -(E[1] + A[1] * pm(ss.mag()) + C[1] * pm(.0001000001)) / (B[1] - 1);
        st.add("fixed U", fixed);
        I x = X + pm(ss.mag()) + M * fixed, y = Y + pm(ss.mag()) * K + fixed;
        st.add("fixed x", x);
        st.add("fixed y", y);
        need(x.lo() > 6.10821 && x.hi() < 6.10857 && y.lo() > 4.79236 && y.hi() < 4.79293,
             "periodic point");
        need(lower.lo() > 1.9 && upper.hi() < 2.6 && G.mag() < .00000094, "g_r");
    }
    st.print();
    need(E[0].mag() < 3.1e-8 && E[1].mag() < 3.1e-8 && ss.mag() < (small ? .0000111 : .000099) &&
             uu.lo() > b && neg.hi() < -b && g.mag() < slope.r &&
             L.lo() > (small ? 1.02774 : 1.019) && L.hi() < (small ? 1.03093 : 1.039),
         "graph");
}
int main() {
    env();
    graph(true);
    graph(false);
    finite_run();
    puts("PASS");
}
