// The cap, the separatrix, the fixed-time passage and the four
// covering ordinates. Derivatives at the entrance are at fixed time.
#include "launch.hpp"
V eigen(V x, I r) {
    I a = 1 + lam(r) / 10, b = dec(9, 10) - a;
    return {(x[1] - b * x[0]) / (a - b), (a * x[0] - x[1]) / (a - b), x[2]};
}
constexpr double halfwidth = .004000001;
void entry(I range, Stats &st) {
    auto test = [&](I y, I o, I r) {
        Cell s = strip(y, o, r);
        source(s);
        auto w = flow<16>(s, true, 0, .03125, 10);
        V e = eigen(w.x, r), f = eigen(Field{false, r, 0}.f(w.x), r);
        I slack = dec(21, 1000) * e[2] - e[1].mag();
        check(e[0].mag() < 1 && e[2].lo() > 0 && e[2].hi() < 10.899999999 && slack.lo() > 0);
        I pos = y - c0(r);
        bool left = pos.lo() <= -.019999999, right = pos.hi() >= .019999999;
        if (left)
            check((-e[0] - .600000001 * I(e[1].mag())).lo() > 0);
        if (right)
            check((e[0] - .600000001 * I(e[1].mag())).lo() > 0);
        Stats local;
        for (double slope : {.544999999, 2.400000001}) {
            V d = eigen(w.d[0] + w.d[1] * (slope - s.d[0][0]), r);
            check(d[0].lo() > 1.5 && d[0].hi() < 3.599999999);
            I dv = d[1] / d[0], dz = d[2] / d[0];
            check(dv.mag() < .25 && dz.mag() < .899999999);
            V blade = cross(f, d);
            I A = -blade[1];
            check(A.lo() > 56);
            I B = blade[0] / A, C = blade[2] / A;
            check(B.mag() < .239999999 && C.mag() < .074999999);
            local.add("du", d[0]);
            local.add("dv_du", dv);
            local.add("dz_du", dz);
            local.add("A", A);
            local.add("B_A", B);
            local.add("C_A", C);
        }
        for (auto &item : local.bounds)
            st.add(item.first, hull(item.second.first, item.second.second));
        st.add("u", e[0]);
        st.add("v", e[1]);
        st.add("z", e[2]);
        st.add("side_slack", slack);
        if (left)
            st.add("left_sign", -e[0] - .600000001 * I(e[1].mag()));
        if (right)
            st.add("right_sign", e[0] - .600000001 * I(e[1].mag()));
        add_source(st, s);
        return true;
    };
    Domain{hull(-1.165000001, -.474999999), pm(halfwidth), range}.cover(test, st, {1, .5, .3});
}
void jumps(I range, Stats &st) {
    for (int sign : {-1, 1})
        for (bool near : {true, false}) {
            auto test = [&](I, I o, I r) {
                I y = near ? c0(r) + sign * wide(dec(85, 1000), .085)
                           : (sign < 0 ? I(-2.25) : wide(dec(61, 100), .61));
                auto w = flow<15>(strip(y, o, r), true, 0, .03125, -1);
                V p = reflect(w.x, sign);
                check((p[0] - p[1]).lo() > 0 && p[1].lo() > (near ? -4.139999999 : -.75));
                st.add(near ? (sign < 0 ? "near_L" : "near_R") : (sign < 0 ? "far_L" : "far_R"),
                       p[1]);
                return true;
            };
            Domain{0, pm(halfwidth), range}.cover(test, st, {0, 1, .45});
        }
}
I scale() { return 1 + I(K) * M; }
I width(I r) { return .0045 + .012 * delta(r); }
V line(I t, I r) {
    I s = .078 * delta(r) + t, u = U(r);
    return {X0 + s + M * u, Y0 - K * s + u, r - 1};
}
void bracket(I range, Stats &st) {
    auto test = [&](I, I, I r) {
        I w = width(r);
        V l = line(-w, r), h = line(w, r);
        I a = l[0] - curve(l[1], r).x, b = h[0] - curve(h[1], r).x;
        I ymin = h[1], buffer = top(r) - l[1];
        I at3 = F(strip(3, pm(halfwidth), r).range()) - U(r);
        check(a.hi() < -halfwidth && b.lo() > halfwidth && ymin.lo() > 4 && buffer.lo() > 0 &&
              at3.hi() < -.000004001);
        st.add("left_offset", a);
        st.add("right_offset", b);
        st.add("cap_y", wide(ymin, l[1]));
        st.add("below_aux", buffer);
        st.add("at3", at3);
        return true;
    };
    Domain{0, 0, range}.cover(test, st, {0, 0, 1});
}
void cap(I range, Stats &st) {
    auto test = [&](I t, I, I r) {
        I ur = .85 / scale();
        Cell c{line(t.c, r.c),
               Mat{V{1, -K, 0}, V{}, V{.078 + M * ur, ur - I(.078) * K, 1}},
               r.c,
               {0, 0, 1},
               {pm(t.r), 0, pm(r.r)}};
        auto w = flow<20>(c, true, 0, .015625, -1);
        check((w.x[0] - w.x[1]).lo() > 0 && w.t.lo() > .5);
        auto df = [](V z) { return (z[1] + K * z[0]) / scale(); };
        I a = df(w.d[0]), b = df(w.d[2]) - ur;
        I value = F(w.center) - U(r.c) + a * pm(t.r) + b * pm(r.r);
        check(value.hi() < -.000004001);
        st.add("cap_F_minus_U", value);
        st.add("cap_dt", a);
        st.add("cap_dr", b);
        return true;
    };
    Domain{pm(width(range).hi()), 0, range}.cover(test, st, {1, 0, 1});
}
void tips(I range, Stats &st) {
    auto test = [&](I, I, I r) {
        Cell init{
            launch(r.c).first, Mat{V{}, V{}, launch(r).second}, r.c, {0, 0, 1}, {0, 0, pm(r.r)}};
        auto t = flow<21>(init, false, 0, .015625, -1);
        I clearance = t.x[1] - bottom(r);
        check((t.x[0] - t.x[1]).lo() > 0 && t.x[1].hi() < -6 && clearance.lo() > 0);
        auto g = curve(t.x[1], r);
        I off =
            t.center[0] - curve(t.center[1], r.c).x + (t.d[2][0] - g.y * t.d[2][1] - g.r) * pm(r.r);
        check(off.mag() < .001499999);
        // Reflect once before the next physical hit, giving the folded A1 directly.
        Cell q{reflect(t.center, -1),
               Mat{V{}, V{}, reflect(t.d[2], -1)},
               r.c,
               {0, 0, 1},
               {0, 0, pm(r.r)}};
        auto a = flow<21>(q, true, 0, .015625, -1);
        check((a.x[0] - a.x[1]).lo() > 0 && a.x[1].lo() > 4 && a.t.lo() > .5 && t.t.lo() > .5);
        I df = (a.d[2][1] + K * a.d[2][0] - .85) / scale();
        I value = F(a.center) - U(r.c) + df * pm(r.r);
        check(value.hi() < -.000016001);
        st.add("tip_y", t.x[1]);
        st.add("tip_offset", off);
        st.add("tip_above_bottom", clearance);
        st.add("A1_y", a.x[1]);
        st.add("A1_F_minus_U", value);
        st.add("A1_dr", df);
        return true;
    };
    Domain{0, 0, range}.cover(test, st, {0, 0, 1});
}
int main() {
    env();
    using Job = std::pair<string, void (*)(I, Stats &)>;
    for (auto job : {Job{"entry", entry}, Job{"jumps", jumps}, Job{"bracket", bracket},
                     Job{"cap", cap}, Job{"tips", tips}}) {
        for (int j = 0; j < pieces; j++) {
            Stats st;
            I r = slab(j);
            printf("block %s %d 1 %.17g %.17g\n", job.first.c_str(), j, r.lo(), r.hi());
            fflush(stdout);
            job.second(r, st);
            need(st.cells > 0 && !st.skipped, "incomplete");
            finite_run();
            st.print();
        }
    }
    puts("PASS");
}
