#include "images.hpp"
// In the exit plane the physical inputs are parameterized by z and v.
void face(double l, double h) {
    Stats st;
    long outside = 0;
    auto verify = [&](I z, I v, I r) {
        if ((I(abs(v.c)) - v.r - dec(22, 1000) * z).lo() > 0) {
            outside++;
            return;
        }
        I a = 1 + lam(r.c) / 10;
        Cell s{{1 + I(v.c), a + (dec(9, 10) - a) * v.c, z.c},
               Mat{V{0, 0, 1}, V{1, -dec(1, 10) - lam(r) / 10, 0},
                   V{0, (1 - v) / (2 * lam(r) + 11), 0}},
               r.c,
               V{0, 0, 1},
               V{pm(z.r), pm(v.r), pm(r.r)}};
        auto w = flow(s, false, 0, .03125, -1);
        test(s, w, w.d[0] + w.d[1] * .040000001, w.d[0] - w.d[1] * .040000001, 1, st, .305, .001);
    };
    printf("face %.7g %.7g\n", l, h);
    fflush(stdout);
    Region{hull(l, h), pm(.0220001 * h), R()}.split(verify, st, {.2, 1, .25});
    printf("outside %ld\n", outside);
    st.leaves -= outside;
    st.print();
}
int main() {
    env();
    double z[] = {0, .25, 1., 2., 3., 4., 5., 6., 6.50000001, 7., 7.5, 8., 8.5};
    for (int j = 0; j < 12; j++)
        face(z[j], z[j + 1]);
    finite_run();
    puts("PASS");
}
