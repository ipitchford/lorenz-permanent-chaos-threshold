#include "domains.hpp"
I a0 = sqroot(beta() * (r0() - 1)), Q = a0 - Y, H = (a0 - X) / Q, C = dec(65, 1000) / Q;
void transition() {
    I da = sqroot(beta() * (R() - 1)) - a0;
    I s = pm(.0000990001), u = hull(.0047999999, .0057000001);
    I t = (u - K * s - da) / Q;
    I e = ((1 - H) * da - (1 + H * K) * s + (H - M) * u) / (Q * (1 - t)) + C * t;
    show("join t", t);
    show("e", e);
    puts("");
    need(t.lo() > .00155 && t.hi() < .00189 && e.mag() < .000051, "join");
}
void corridor(double lo, double hi) {
    Stats st;
    auto verify = [&](I t, I v, I r) {
        I a = sqroot(beta() * (r - 1)), limit = dec(7, 100000) + dec(11, 1000) * t;
        // Enclose all e = v E(t) in a rectangle and differentiate in
        // the independent variables t,e on that larger rectangle.
        I e = v * limit;
        Cell s{{-H + C * t.c - e.c, -1, 0},
               Mat{V{C, 0, 0}, V{-1, 0, 0}, V{}},
               Q * (1 - I(t.c)),
               V{-Q, 0, 0},
               V{pm(t.r), pm(e.r), 0}};
        auto w = flow(s, true, a.c, .03125, -1, pm(a.r));
        I x = w.x[0], y = w.x[1];
        check(y.hi() < -.8 && w.t.lo() > .5 && w.t.hi() < .9);
        I D = 1 + w.center[1];
        I g = w.center[0] / w.center[1] - H + C * (I(t.c) + (1 - I(t.c)) * D);
        for (int j = 0; j < 2; j++) {
            I dx = w.d[j][0], dy = w.d[j][1];
            I dt = (j == 0 ? -y : I(0)) + (1 - t) * dy;
            I dg = (dx - (x / y) * dy) / y + C * dt;
            D = D + dy * s.rad[j];
            g = g + dg * s.rad[j];
        }
        check(D.lo() > (.005 * t).hi() && D.hi() < (.053 * t).lo() && g.mag() < (.82 * limit).lo());
        st.add("d/t", hull((I(D.lo()) / t.hi()).lo(), (I(D.hi()) / t.lo()).hi()));
        st.add("d", D);
        st.add("E-slack", limit - g.mag());
        st.add("time", w.t);
    };
    printf("t %.9g %.9g\n", lo, hi);
    fflush(stdout);
    Region{hull(lo, hi), pm(1), R()}.split(verify, st, {1, .00015 + .001 * lo, .08});
    st.print();
}
int main() {
    env();
    transition();
    double e[] = {.0014999999, .003, .01, .05, .2, .4, .6, .8, 1};
    for (int i = 0; i < 8; i++)
        corridor(e[i], e[i + 1]);
    finite_run();
    puts("PASS");
}
