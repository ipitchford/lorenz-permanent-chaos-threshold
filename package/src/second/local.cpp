#include "images.hpp"
V eigen(V x, I r) {
    I a = 1 + lam(r) / 10, b = dec(9, 10) - a;
    return {(x[1] - b * x[0]) / (a - b), (a * x[0] - x[1]) / (a - b), x[2]};
}
void enter(bool rect) {
    Stats st;
    auto verify = [&](I y, I o, I r) {
        Cell s = rect ? Cell{{I(2.43630) + o.c, y.c, I(r.c) - 1},
                             Mat{V{0, 1, 0}, V{1, 0, 0}, V{0, 0, 1}},
                             r.c,
                             {0, 0, 1},
                             {pm(y.r), pm(o.r), pm(r.r)}}
                      : strip(y, o, r);
        auto z = s.range();
        I speed = beta() * z[2] - z[0] * z[1];
        I m = rect ? I(0) : curve(y, 1);
        check(z[0].lo() > 0 && (z[0] - y).lo() > 0 && speed.lo() > 10 && speed.hi() < 100);
        if (!rect)
            check(m.lo() > .56 && m.hi() < 1.60);
        auto w = flow(s);
        auto e = eigen(w.x, r);
        V field = eigen(Field{false, r, 0}.f(w.x), r);
        check(e[0].mag() < (rect ? .131 : .91) && e[1].mag() < (rect ? .028 : .17) &&
              e[2].lo() > (rect ? 8.4 : 8.0) && e[2].hi() < (rect ? 8.46 : 8.5));
        double l = rect ? -.83134335 : -.95099999, h = rect ? -.77134337 : -.65100001;
        if (y.lo() <= l) {
            check(e[0].hi() < -.035);
            st.add("low u", e[0]);
        }
        if (y.hi() >= h) {
            check(e[0].lo() > .035);
            st.add("high u", e[0]);
        }
        for (double slope : {.55999999, 1.60000001}) {
            V d = eigen(w.d[0] + w.d[1] * (slope - m), r);
            check(d[0].lo() > 3);
            I b = d[1] / d[0], c = d[2] / d[0];
            check(b.mag() < .20 && c.mag() < .65);
            V W = cross(field, d);
            I A = -W[1];
            check(A.lo() > 78 && (W[0] / A).mag() < .16 && (W[2] / A).mag() < .04);
            st.add("du", d[0]);
            st.add("b", b);
            st.add("c", c);
            st.add("A", A);
            st.add("B/A", W[0] / A);
            st.add("C/A", W[2] / A);
        }
        st.add("u", e[0]);
        st.add("v", e[1]);
        st.add("z", e[2]);
        st.add("speed", speed);
    };
    printf("entrance rect=%d\n", rect);
    Region{rect ? I(-.80134336, .030000001) : I(-.801, .1500001),
           pm(rect ? .040000001 : .001500001), R()}
        .split(verify, st, {1, .6, .1});
    st.print();
}
int main() {
    env();
    enter(true);
    enter(false);
    finite_run();
    puts("PASS");
}
