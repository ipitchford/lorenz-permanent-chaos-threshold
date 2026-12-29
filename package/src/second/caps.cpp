#include "domains.hpp"
void caps(bool upper) {
    Stats st;
    I l = upper ? dec(4791, 1000) : dec(-605, 100);
    I h = upper ? dec(4795, 1000) : dec(-6046, 1000);
    auto verify = [&](I y, I o, I r) {
        Cell s = strip(y, o, r);
        if (!upper) check(s.range()[0].hi() < -.45);
        V c = s.x;
        Mat d = s.d;
        if (!upper) {
            Result w = flow(s, true, 0, .03125, -1);
            c = w.center;
            d = w.d;
        }
        double sign = upper ? 1 : -1;
        V p = coord(c * sign - V{X, Y, 0});
        for (auto &D : d)
            D = coord(D * sign);
        V j = p + mv(d, s.rad);
        check(j[0].mag() < (upper ? .002 : .00053) && j[1].mag() < .0048);
        I gate = j[1] + pm(.0003100001);
        if (y.lo() <= l.hi())
            check((gate * sign).hi() < 0);
        if (y.hi() >= h.lo())
            check((gate * sign).lo() > 0);
        I m = upper ? hull(.559999, 1.600001) : hull(.899999, 1.600001);
        V D = d[0] + d[1] * (m - curve(y, 1));
        I L = (D[1] + pm(.01000001) * D[0]) * sign;
        check(L.lo() > .93);
        st.add("s", j[0]);
        st.add("u", j[1]);
        st.add("signed gradient", L);
        if (y.lo() <= l.hi())
            st.add("H at low edge", gate);
        if (y.hi() >= h.lo())
            st.add("H at high edge", gate);
    };
    printf("%s\n", upper ? "upper" : "lower");
    Region{wide(l, h), pm(.001500001), R()}.split(verify, st, {1, .45, .15});
    st.print();
}
int main() {
    env();
    caps(true);
    caps(false);
    finite_run();
    puts("PASS");
}
