#include "domains.hpp"
I center_offset(const Result &w, V rad, int sign) {
    I y = sign * w.x[1], d = curve(y, 1);
    I output = sign * w.center[0] - curve(sign * w.center[1]);
    for (int i = 0; i < 3; i++)
        output = output + sign * (w.d[i][0] - d * w.d[i][1]) * rad[i];
    return output;
}
void test(Cell s, Result w, V u, V v, int sign, Stats &st, double threshold, double side) {
    V a = w.x;
    I y = sign * a[1], x = sign * a[0];
    I gap = x - y, t = w.t, speed = beta() * a[2] - x * y;
    check(speed.lo() > 10 && gap.lo() > 0 && t.lo() > .5);
    check(y.lo() > -6.125 && y.hi() < 4.875);
    check(min(u[1].lo(), v[1].lo()) > threshold);
    I m = wide(u[0] / u[1], v[0] / v[1]);
    double slope = x.lo() < -.44999999 ? .9 : .56;
    check(m.lo() > slope + .01 && m.hi() < 1.59);
    I o = center_offset(w, s.rad, sign);
    check(o.mag() < side);
    st.add("D_y", wide(u[1], v[1]));
    st.add("m", m);
    st.add("m-lo", m - slope);
    st.add("t", t);
    st.add("speed_out", speed);
    st.add("x-y", gap);
    st.add("y_ret", y);
    st.add("offset", o);
}
