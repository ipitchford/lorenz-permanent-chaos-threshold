#include "images.hpp"
void strip_test(double l, double h, int sign) {
    Stats st;
    printf("strip %.8g to %.8g\n", l, h);
    fflush(stdout);
    auto verify = [&](I y, I o, I r) {
        Cell s = strip(y, o, r);
        V z = s.range();
        I speed = beta() * z[2] - z[0] * z[1];
        I m = curve(y, 1);
        // For input tangents take the union. For the initial graph and
        // destination take the intersection on cells straddling the switch.
        double low = z[0].hi() < -.45000001 ? .9 : .56;
        double graph = z[0].lo() < -.44999999 ? .9 : .56;
        check(m.lo() > graph && m.hi() < 1.6 && speed.lo() > 10 && speed.hi() < 100 &&
              (z[0] - y).lo() > 0);
        auto w = flow(s, true, 0, .03125, -1);
        test(s, w, w.d[0] + w.d[1] * (low - 1e-8 - m), w.d[0] + w.d[1] * (1.60000001 - m), sign, st,
             1.015, .001);
        st.add("start_m", m);
        st.add("speed_in", speed);
    };
    // Seed with equispaced ordinates, then adapt to three input sensitivities.
    int n = int((h - l) * 200) + 1;
    for (int j = 0; j < n; j++) {
        double lo = j ? l + (h - l) * j / n : l, hi = (j + 1 == n ? h : l + (h - l) * (j + 1) / n);
        Region{hull(lo, hi), pm(.0015000001), R()}.split(verify, st, {1, .45, .2});
    }
    st.print();
}
int main() {
    env();
    double y[] = {-6.05000001, -4.25, -2., -1.3, -1.05, -.97, -.9, -.86, -.83129999,
                  -.77140001,  -.74,  -.7, -.63, -.55,  -.35, .5,  2.,   4.79500001};
    for (int j = 0; j < 17; j++)
        if (j != 8)
            strip_test(y[j], y[j + 1], j < 8 ? -1 : 1);
    finite_run();
    puts("PASS");
}
