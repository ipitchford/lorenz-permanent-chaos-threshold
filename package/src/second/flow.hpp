#pragma once
#include "ball.hpp"
// Physical (parameter r) and translated, scaled (parameter q,
// fixed interval a) fields. Write f(x) = Lx + k (0,-xz,xy).
struct Field {
    bool sink;
    I p, a;
    I k() const { return sink ? p : I(1); }
    V lin(V v) const {
        return {10 * (v[1] - v[0]), sink ? v[0] - v[1] - a * v[2] : p * v[0] - v[1],
                (sink ? a * (v[0] + v[1]) : I(0)) - beta() * v[2]};
    }
    V f(V v) const { return lin(v) + V{0, -v[2], v[1]} * (v[0] * k()); }
    I level() const { return sink ? I(0) : p - 1; }
    double bound() const { return max(20., sink ? (2 * a.mag() + 3) : (p.mag() + 1)) + 1; }
};
// Product tails of L1 coefficient norms.
template <int N> I high(const double *x, const double *y) {
    I s = 0, t = 0;
    for (int j = 0; j <= N; j++) {
        s = s + y[N - j];
        t = t + x[j] * s;
    }
    return t;
}
// State and derivative time polynomials. The residual beyond N in
// coefficient space is enclosed by a scalar supersolution. No enclosure
// of the trajectory or the time-N derivative is assumed.
template <int N> struct Series {
    V x[N + 1], v[4][N + 1];
    double tail, dtail;
    void build(Field b, V init, double h, bool deriv) {
        I k = b.k();
        x[0] = init;
        Mat id = eye();
        for (int j = 0; j < 3; j++)
            v[j][0] = id[j];
        v[3][0] = V{};
        for (int n = 0; n < N; n++) {
            I z = 0, y = 0;
            for (int i = 0; i <= n; i++) {
                z = z + x[i][0] * x[n - i][2];
                y = y + x[i][0] * x[n - i][1];
            }
            I s = I(h) / (n + 1);
            V quad{0, -z, y};
            x[n + 1] = (b.lin(x[n]) + quad * k) * s;
            if (deriv)
                for (int j = 0; j < 4; j++) {
                    I dz = 0, dy = 0;
                    for (int i = 0; i <= n; i++) {
                        dz = dz + v[j][i][0] * x[n - i][2] + x[i][0] * v[j][n - i][2];
                        dy = dy + v[j][i][0] * x[n - i][1] + x[i][0] * v[j][n - i][1];
                    }
                    V l = b.lin(v[j][n]) + V{0, -dz, dy} * k;
                    if (j == 3)
                        l = l + (b.sink ? quad : V{0, x[n][0], 0});
                    v[j][n + 1] = l * s;
                }
        }
        double u[N + 1], w[N + 1];
        I U = 0, W = 0;
        for (int i = 0; i <= N; i++) {
            u[i] = norm(x[i]);
            U = U + u[i];
            if (deriv) {
                w[i] = max({norm(v[0][i]), norm(v[1][i]), norm(v[2][i]), norm(v[3][i])});
                W = W + w[i];
            }
        }
        I A = b.bound(), K = k.mag(), H = I(h) / (N + 1);
        I F = A * u[N] + K * high<N>(u, u);
        I den = 1 - H * (A + K * (2 * U + 1));
        need(den.lo() > .1, "tail denominator");
        tail = (H * F / den).hi();
        need(tail < 1, "tail size");
        if (deriv) {
            I rhs = A * w[N] + 2 * K * (high<N>(u, w) + tail * W) +
                    (b.sink ? high<N>(u, u) + 2 * tail * U + I(tail) * tail : u[N] + I(tail));
            I dv = 1 - H * (A + 2 * K * (U + tail));
            need(dv.lo() > .1, "variational tail");
            dtail = (H * rhs / dv).hi();
        }
    }
    static V at(const V *c, I t, double err) {
        V y = c[N];
        for (int i = N - 1; i >= 0; i--)
            y = c[i] + y * t;
        I d = pm(err);
        return y + V{d, d, d};
    }
    V state(I t) const { return at(x, t, tail); }
    V col(I t, int j) const { return at(v[j], t, dtail); }
    Mat mat(I t) const { return {col(t, 0), col(t, 1), col(t, 2)}; }
};
// Each of the four columns has its own interval box in a common
// rotating frame. Column 0 is a centre orbit. Columns 1..3 are
// enclosures of the three derivatives throughout the cell.
struct Cell {
    V x;
    Mat d;
    I p;
    V dp;
    V rad; // independent input offsets, centred at zero
    V range() const { return x + mv(d, rad); }
    I parameters() const { return p + dot(dp, rad); }
};
struct Box {
    Mat q = eye();
    V c[4], u[4]; // c + q*u
    explicit Box(const Cell &s) {
        for (int j = 0; j < 4; j++) {
            V z = j ? s.d[j - 1] : s.x;
            c[j] = mid(z);
            u[j] = z - c[j];
        }
    }
    V get(int j) const { return c[j] + mv(q, u[j]); }
    Mat directions() const { return {get(1), get(2), get(3)}; }
    V range(V r) const { return get(0) + mv(directions(), r); }
    void step(const Mat &l, V a, V g, V dp) {
        Mat p = mm(l, q), Q = frame(p), b = inverse(Q), t = mm(b, p);
        for (int j = 0; j < 4; j++) {
            V y = j ? mv(l, c[j]) + g * dp[j - 1] : a;
            c[j] = mid(y);
            u[j] = mv(b, y - c[j]) + mv(t, u[j]);
        }
        q = Q;
    }
};
inline Mat cofactor(const Mat &l) {
    return {cross(l[1], l[2]), cross(l[2], l[0]), cross(l[0], l[1])};
}
struct Result {
    V center;
    Mat d;
    V x;
    I t;
    // For physical returns only. Hold the projection direction fixed
    // while collecting different possible terminal times.
    double slope = 0;
    V bx{}, residual{};  // B_x, B_y + slope * B_x for each column
};
struct Retry {};
inline void check(bool t) {
    if (!t)
        throw Retry{};
}

template <int N = 17>
Result flow(Cell s, bool section = true, double a = 0, double h = 0.03125, int count = 12,
            I ar = 0) {
    Field f{a != 0, s.parameters(), I(a) + ar}, fc = f;
    fc.p = s.p;
    Box box(s);
    bool ext = count < 0 && !f.sink;
    Cell planes = s;
    if (ext)
        for (auto &d : planes.d)
            d = cross(f.f(s.range()), d);
    // On physical flights intersect ordinary derivatives with exterior-square
    // transport. In the scaled corridor only the ordinary propagation is used.
    Box blade(planes);
    bool initial = section, up = false, collecting = false, central = false;
    Result out{};
    if (!section)
        check((s.range()[2] - f.level()).hi() < 0);
    Series<N> ref, all;
    for (int n = 0; n < 256; n++) {
        V z = box.range(s.rad);
        check(norm(z) < 80);
        ref.build(fc, box.c[0], h, false);
        all.build(f, z, h, true);
        auto time = [&](I t) { return (I(n) + t) * h; };
        if (count < 0) {
            auto height = [&](I t) { return all.state(t)[2] - f.level(); };
            I T(.5, .5);
            I v = height(T);
            if (v.lo() <= 0 && v.hi() >= 0) {
                for (int j = 0; j < 8; j++) {
                    I seg((j + .5) / 8, .0625);
                    v = height(seg);
                    if (v.lo() > 0 || v.hi() < 0)
                        continue;
                    I speed = f.f(all.state(seg))[2];
                    if (speed.lo() > 0) {
                        check(!collecting);
                        continue;
                    }
                    check(speed.hi() < 0);
                    if (initial && n == 0 && j == 0)
                        continue;
                    check(up);
                    // Discard segments by interval Newton only on certified
                    // downward pieces. Repeat for the reference trajectory.
                    auto narrow = [&](bool point, I &t) {
                        const auto &jet = point ? ref : all;
                        auto pos = [&](I u) {
                            V w = jet.state(u);
                            if (point)
                                w = w + mv(all.mat(u), mv(box.q, box.u[0]));
                            return w;
                        };
                        Field b = point ? fc : f;
                        for (int k = 0; k < 7; k++) {
                            I m = max(0., min(1., t.c)), den = b.f(pos(t))[2];
                            if (den.hi() >= 0)
                                break;
                            I y = m - (pos(m)[2] - b.level()) / (h * den);
                            double l = max(t.lo(), y.lo()), r = min(t.hi(), y.hi());
                            if (l > r)
                                return false;
                            t = hull(l, r);
                        }
                        return true;
                    };
                    I t = seg;
                    if (!narrow(false, t))
                        continue;
                    I tc = t;
                    if (narrow(true, tc)) {
                        V w = ref.state(tc) + mv(all.mat(tc), mv(box.q, box.u[0]));
                        for (int i = 0; i < 3; i++)
                            out.center[i] = central ? wide(out.center[i], w[i]) : w[i];
                        central = true;
                    }
                    V w = all.state(t);
                    w[2] = f.level();
                    V F = f.f(w);
                    check(F[2].hi() < 0);
                    Mat l = all.mat(t), m = mm(l, box.q);
                    V g = all.col(t, 3);
                    for (int k = 0; k < 3; k++) {
                        V D = mv(l, box.c[k + 1]) + mv(m, box.u[k + 1]) + g * s.dp[k];
                        D = D - F * ((D[2] - (f.sink ? I(0) : s.dp[k])) / F[2]);
                        if (ext) {
                            Mat b = cofactor(l);
                            Mat change = mm(b, blade.q);
                            V base = mv(b, blade.c[k + 1]) + cross(F, g) * s.dp[k];
                            V B = base + mv(change, blade.u[k + 1]);
                            if (!collecting && k == 0 && abs(B[0].c) > .1)
                                out.slope = -B[1].c / B[0].c;
                            V row{out.slope, 1, 0};
                            I proj = dot(row, base);
                            for (int i = 0; i < 3; ++i)
                                proj = proj + dot(row, change[i]) * blade.u[k + 1][i];
                            out.bx[k] = collecting ? wide(out.bx[k], B[0]) : B[0];
                            out.residual[k] = collecting ? wide(out.residual[k], proj) : proj;
                            V alt{(B[1] + F[0] * s.dp[k]) / F[2], (F[1] * s.dp[k] - B[0]) / F[2],
                                  s.dp[k]};
                            for (int i = 0; i < 3; i++)
                                D[i] = common(D[i], alt[i]);
                        }
                        for (int i = 0; i < 3; i++)
                            out.d[k][i] = collecting ? wide(out.d[k][i], D[i]) : D[i];
                        out.x[k] = collecting ? wide(out.x[k], w[k]) : w[k];
                    }
                    out.t = collecting ? wide(out.t, time(t)) : time(t);
                    collecting = true;
                }
            }
            I end = height(1);
            if (end.lo() > 0)
                up = true;
            if (collecting && end.hi() < 0) {
                check(central);
                out.center[2] = fc.level();
                V bound = out.center + mv(out.d, s.rad);
                for (int j = 0; j < 3; j++)
                    out.x[j] = common(out.x[j], bound[j]);
                return out;
            }
        } else {
            if (n == 0)
                check(f.f(all.state({.5, .5}))[2].hi() < 0);
            else
                check((all.state({.5, .5})[2] - f.level()).hi() < 0);
        }
        Mat l = all.mat(1);
        V g = all.col(1, 3);
        box.step(l, ref.state(1), g, s.dp);
        if (ext)
            blade.step(cofactor(l), {}, cross(f.f(box.range(s.rad)), g), s.dp);
        if (n + 1 == count)
            return {box.get(0), box.directions(), box.range(s.rad), time(1)};
    }
    throw Retry{};
}
