#include "checks.hpp"

void regular(I range, int sign, Stats &st) {
    auto test = [&](I y, I o, I r) {
        if (y.lo() > top(r).hi() || y.hi() < bottom(r).lo())
            return false;
        Cell s = strip(y, o, r);
        source(s);
        auto w = flow<14>(s, true, 0, .03125, -1);
        bool join = y.lo() <= -4 && y.hi() >= -4;
        image(st, s, w, sign, input_low(y) - s.d[0][0], 2.400000001 - s.d[0][0], 1.010000001,
              .001499999, join);
        add_source(st, s);
        return true;
    };
    double l = sign < 0 ? bottom(range).lo() : -.475000001;
    double h = sign < 0 ? -1.164999999 : top(range).hi();
    double previous = l;
    for (int j = 1; j <= 64; j++) {
        double next = j == 64 ? h : l + (h - l) * j / 64;
        need(previous < next, "ordinate partition");
        Domain{hull(previous, next), pm(.004000001), range}.cover(test, st, {1, .36, .45});
        previous = next;
    }
}
void face(I range, Stats &st) {
    auto test = [&](I z, I v, I r) {
        if ((I(abs(v.c)) - v.r - dec(21, 1000) * z).lo() > 0)
            return false;
        auto s = outgoing(z, v, r);
        auto w = flow<14>(s, false, 0, .03125, -1);
        image(st, s, w, 1, -.075000001, .075000001, .260000001, .001499999);
        return true;
    };
    // Seed on a dyadic grid. Only a strict outside test may discard a cell.
    for (int j = 0; j < 44; ++j) {
        double l = j / 4., h = j == 43 ? 10.900000001 : (j + 1) / 4.;
        I z = hull(l, h);
        double limit = (dec(21, 1000) * z).hi();
        double a = -limit;
        for (int i = 1; i <= 16; i++) {
            double b = i == 16 ? limit : (i - 8) * limit / 8;
            need(a < b, "v partition");
            Domain{z, hull(a, b), range}.cover(test, st, {1, 4, 1});
            a = b;
        }
    }
}
int main(int argc, char **argv) {
    env();
    need(argc == 2, "usage: sweep regular|face");
    string job = argv[1];
    need(job == "regular" || job == "face", "unknown job");
    for (int i = 0; i < pieces; ++i) {
        I range = slab(i);
        for (int sign : {-1, 1}) {
            if (sign < 0 && job == "face")
                continue;
            Stats st;
            printf("block %s %d %d %.17g %.17g\n", job.c_str(), i, sign, range.lo(), range.hi());
            fflush(stdout);
            if (job == "face")
                face(range, st);
            else
                regular(range, sign, st);
            need(st.cells > 0 && (sign > 0 || st.bounds.count("join")), "empty cover");
            finite_run();
            st.print();
        }
    }
    puts("PASS");
}
