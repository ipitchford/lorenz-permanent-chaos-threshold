// Independent internal consistency tests. These do not replace the covers.
#include "domains.hpp"
int main() {
    env();
    I a0 = sqroot(beta() * (r0() - 1)), Q = a0 - Y;
    I H = (a0 - X) / Q, C = dec(65, 1000) / Q;
    int points = 0;
    for (int j : {-1, 0, 1}) {
        I r = dec(240579 + j), a = sqroot(beta() * (r - 1));
        for (double t : {.0015, .025, .1, .25, .5, .8, .95})
            for (int i : {-1, 0, 1}) {
                I q = Q * (1 - I(t)), e = i * (dec(7, 100000) + dec(11, 1000) * t),
                  h = H - C * t + e;
                // Compare fixed-q chart and physical coordinates, including the
                // derivatives with respect to initial q and h.
                Cell phys{
                    {a - q * h, a - q, r - 1}, Mat{V{-h, -1, 0}, V{-q, 0, 0}, V{}}, r, {}, {}};
                Cell normed{{-h, -1, 0}, Mat{V{}, V{-1, 0, 0}, V{}}, q, {1, 0, 0}, {}};
                auto p = flow<23>(phys, true, 0, .015625, -1);
                auto n = flow<23>(normed, true, a.c, .015625, -1, pm(a.r));
                common(p.t, n.t);
                for (int k = 0; k < 2; k++) {
                    common(p.x[k], a + q * n.x[k]);
                    common(p.d[0][k], n.x[k] + q * n.d[0][k]);
                    common(p.d[1][k], q * n.d[1][k]);
                }
                ++points;
            }
    }
    printf("physical versus scaled values, times and both columns at %d points\n", points);
    I y = dec(4795, 1000);
    auto w = flow<23>(strip(y, 0, r0()), true, 0, .015625, -1);
    I d = w.d[0][1] + (I(.56) - curve(y, 1)) * w.d[1][1];
    show("upper extension D_y", d);
    puts("");
    need(d.hi() < 1.021 && d.lo() > 1.015, "negative control");
    finite_run();
    puts("PASS");
}
