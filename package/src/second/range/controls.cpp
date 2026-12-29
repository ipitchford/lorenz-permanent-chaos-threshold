// Compare time subdivisions and different initial tangent bases.
// Point witnesses bound how far the uniform margins could improve.
#include "checks.hpp"
void compare(const Cell &c, bool section, I slope) {
    auto w = flow<14>(c, section, 0, .03125, -1);
    Cell other = c;
    other.d[0] = c.d[0] + c.d[1] * slope;
    other.d[1] = c.d[1] - c.d[0];
    // This test rebases derivatives at a point with no input radii.
    for (auto d : c.rad)
        need(d.r == 0, "point inputs required");
    auto a = flow<22>(other, section, 0, .015625, -1);
    common(w.t, a.t);
    for (int j = 0; j < 3; j++) {
        common(w.x[j], a.x[j]);
        common(w.d[0][j] + slope * w.d[1][j], a.d[0][j]);
        common(w.d[1][j] - w.d[0][j], a.d[1][j]);
        common(w.d[2][j], a.d[2][j]);
    }
}
int main() {
    env();
    int n = 0;
    for (double r : {24.058, 24.06, 24.4, 470. / 19, 24.741}) {
        for (double y : {-6.06, -4., -1.165, -.475, 2., 4.8}) {
            auto s = strip(y, .003, r);
            compare(s, true, input_low(y) - s.d[0][0]);
            ++n;
        }
        for (double z : {0., 1., 5., 10.9}) {
            auto s = outgoing(z, .02 * z, r);
            compare(s, false, .075);
            ++n;
        }
    }
    printf("point comparisons %d\n", n);
    I r = dec(24058, 1000);
    auto s = strip(top(r) - 1e-7, .0039999, r);
    auto w = flow<22>(s, true, 0, .015625, -1);
    I d = w.d[0][1] + (.5450001 - s.d[0][0]) * w.d[1][1];
    show("upper band Dy", d);
    puts("");
    need(d.lo() > 1.016 && d.hi() < 1.0161, "expansion witness");
    // Check a point strictly inside the cap as well.
    Cell retained = strip(4.7915, .0039999, r);
    auto hit = flow<22>(retained, true, 0, .015625, -1);
    I dr = hit.d[0][1] + (.5450001 - retained.d[0][0]) * hit.d[1][1];
    I cap = F(retained.range()) - U(r);
    show("retained Dy", dr);
    show("F-U", cap);
    puts("");
    need(cap.hi() < -.0001 && dr.hi() < 1.0166, "retained expansion witness");

    // Negative control for omitting the restriction below -4.
    auto low = flow<22>(strip(bottom(r) + 1e-7, .0039999, r), true, 0, .015625, -1);
    V img = reflect(low.x, -1);
    I excess = img[1] - top(r), fail = F(img) - U(r);
    show("untrimmed overshoot", excess);
    show("F(P)-U", fail);
    puts("");
    need((img[0]-img[1]).lo() > 0 && excess.lo() > .009 && fail.lo() > .026,
         "pullback negative control");
    r = dec(24741, 1000);
    Cell bottom_point = strip(bottom(r) + 1e-7, .0039999, r);
    auto b = flow<22>(bottom_point, true, 0, .015625, -1);
    I pullback = F(reflect(b.x, -1)) - U(r);
    show("lower F(P)-U", pullback);
    need((F(bottom_point.range()) - U(r)).hi() < 0 && pullback.hi() < -.07 &&
         (b.x[1]-b.x[0]).lo() > 0, "offset point membership");
    I off = -b.x[0] - curve(-b.x[1], r).x;
    show("lower band offset", off);
    puts("");
    need(off.hi() < -.00070 && off.lo() > -.000725, "offset witness");
    // A deliberately excessive lower expansion requirement must fail.
    Stats st;
    bool rejected = false;
    try {
        image(st, s, w, 1, .5450001 - s.d[0][0], 2.4 - s.d[0][0], 1.017, .004);
    } catch (const Retry &) {
        rejected = true;
    }
    need(rejected, "accepted excessive growth");
    finite_run();
    puts("PASS");
}
