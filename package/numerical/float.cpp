// Exploratory section and tangent integrator, deliberately unvalidated.
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <cmath>
#include <vector>
using namespace std;
constexpr double rc = 24.0579;
struct V {
    double x, y, z;
};
struct J {
    V a, b;
    double time;
};
template <class T> struct Vec {
    T x, y, z;
};
template <int N, class T> void jet(Vec<T> *a, Vec<T> *v, T r, T h) {
    for (int n = 0; n < N; n++) {
        T p = 0, q = 0, dp = 0, dq = 0;
        for (int j = 0; j <= n; j++) {
            p += a[j].x * a[n - j].z;
            q += a[j].x * a[n - j].y;
            if (v) {
                dp += v[j].x * a[n - j].z + a[j].x * v[n - j].z;
                dq += v[j].x * a[n - j].y + a[j].x * v[n - j].y;
            }
        }
        T k = h / (n + 1);
        auto step = [&](Vec<T> w, T xz, T xy) -> Vec<T> {
            return {k * 10 * (w.y - w.x), k * (r * w.x - w.y - xz), k * (xy - 8 * w.z / 3)};
        };
        a[n + 1] = step(a[n], p, q);
        if (v)
            v[n + 1] = step(v[n], dp, dq);
    }
}
template <int N, class T> Vec<T> val(Vec<T> *a, T s) {
    Vec<T> w = a[N];
    for (int i = N - 1; i >= 0; i--)
        w = {a[i].x + s * w.x, a[i].y + s * w.y, a[i].z + s * w.z};
    return w;
}
template <int N, class T>
Vec<T> fly(Vec<T> x, T r, T h, Vec<T> *d = nullptr, double *time = nullptr) {
    Vec<T> a[N + 1], v[N + 1];
    for (int i = 0; i < 2000; i++) {
        a[0] = x;
        if (d)
            v[0] = *d;
        jet<N>(a, d ? v : nullptr, r, h);
        auto w = val<N>(a, T(1));
        if (x.z > r - 1 && w.z <= r - 1) {
            T s = (x.z - r + 1) / (x.z - w.z);
            for (int j = 0; j < 7; j++) {
                w = val<N>(a, s);
                s -= (w.z - r + 1) / (h * (w.x * w.y - 8 * w.z / 3));
            }
            w = val<N>(a, s);
            if (d) {
                *d = val<N>(v, s);
                T dt = -d->z / (w.x * w.y - 8 * w.z / 3);
                d->x += 10 * (w.y - w.x) * dt;
                d->y += (w.x - w.y) * dt;
                d->z = 0;
            }
            if (time)
                *time = double(h * (i + s));
            w.z = r - 1;
            return w;
        }
        x = w;
        if (d)
            *d = val<N>(v, T(1));
    }
    fprintf(stderr, "missing return\n");
    exit(2);
}
J hit(double x, double y, double r, double m = 1, double h = .022) {
    Vec<double> d{m, 1, 0};
    double t;
    auto w = fly<22>(Vec<double>{x, y, r - 1}, r, h, &d, &t);
    return {{w.x, w.y, w.z}, {d.x, d.y, 0}, t};
}
V tip(double r, double h = .022) {
    double e = 1e-8, l = (sqrt(81 + 40 * r) - 11) / 2;
    auto w = fly<22>(Vec<double>{e, e * (1 + l / 10), 0}, r, h);
    return {w.x, w.y, w.z};
}
double gap(double r, double h = .022) {
    V q = tip(r, h);
    auto a = hit(-q.x, -q.y, r, 1, h).a;
    double z = 0;
    for (int i = 0; i < 5; i++) {
        auto w = hit(a.x, a.y, r, 1, h).a;
        z = w.y - a.y;
        a = w;
    }
    return z;
}
double root(double h = .022) {
    double l = 24.0578, u = 24.058;
    for (int i = 0; i < 35; i++) {
        double m = (l + u) / 2;
        if (gap(m, h) > 0)
            l = m;
        else
            u = m;
    }
    return (l + u) / 2;
}
#ifdef SAMPLE
int main() {
    V w = tip(rc);
    printf("%.16g %.16g 1.4\n", w.y, w.x);
    for (int j = 0; j <= 5000; j++) {
        double t = j / 5000.;
        double y = -.80134336 + 5.61 * t * t * t * t;
        double x = 2.4363 + (y + .80134336) * (.75 - .017 * (y + .80134336));
        auto p = hit(x, y, rc, .75 - .034 * (y + .80134336));
        if (p.a.x > p.a.y)
            printf("%.16g %.16g %.16g\n", p.a.y, p.a.x, p.b.x / p.b.y);
    }
    fprintf(stderr, "tip %.13f %.13f gap %.11g %.11g root %.14f\n", w.x, w.y, gap(24.0578),
            gap(24.058), root());
}
#endif
#ifdef REFERENCE
#include "hermite.hpp"
double curve(double y, int k = 0) {
    if (y < -6.125 || y > 4.875)
        exit(6);
    return cubic(min(351, int(32 * (y + 6.125))), y, k);
}
#else
constexpr double coeff[] = {
#include "curve.inc"
};
template <class T> T curve(T y, int k = 0) {
    T w = 0;
    for (int i = 16; i >= k; i--)
        w = w * y + (k ? T(coeff[i]) * i : T(coeff[i]));
    return w;
}
#endif
double cut(double r, double o) {
    double l = -.85, u = -.75;
    for (int j = 0; j < 43; j++) {
        double y = (l + u) / 2;
        V a = hit(curve(y) + o, y, r).a;
        if (a.x > a.y)
            u = y;
        else
            l = y;
    }
    return (l + u) / 2;
}
#ifdef SWEEP
int main() {
    double d = 10, s = 10, c = 10, e = 0, md = 0, mc = 0, mt = 0;
    int n = 0;
    for (int i = -2; i <= 2; i++)
        for (int j = -2; j <= 2; j++) {
            double r = rc + i * 5e-5, o = j * .00075, b = cut(r, o);
            for (int k = -24; k <= 3600; k++) {
                double y = k < 0 ? b + (k % 2 ? 1 : -1) * pow(10., floor(k / 2.) - 1)
                                 : (-6.05 + k * (10.845 / 3600));
                double x = curve(y) + o, l = x < -.45 ? .90 : .56;
                for (double m : {l, 1.6}) {
                    auto p = hit(x, y, r, m);
                    int sign = y > b ? 1 : -1;
                    double z = p.a.y * sign, a = p.a.x * sign, t = p.b.x / p.b.y;
                    d = min(d, p.b.y);
                    s = min(s, a - z);
                    c = min({c, t - (a < -.45 ? .9 : .56), 1.6 - t});
                    e = max(e, abs(a - curve(z)));
                    md = max(md, z - 4.795);
                    mc = max(mc, -6.05 - z);
                    mt = max(mt, p.time);
                    n++;
                }
            }
        }
    printf("n=%d min expansion=%.10g cone slack=%.10g side=%.10g max offset=%.9g tmax=%.5g\n", n, d,
           c, s, e, mt);
    printf("extension beyond y bands (input includes extensions) %.8g %.8g\n", mc, md);
    for (double h : {.022, .014}) {
        double r0 = root(h), v = 0;
        printf("root %.14f h=%.4g\n", r0, h);
        for (int i = 0; i <= 200; i++) {
            double r = 24.0578 + i * 1e-6, w = gap(r, h);
            if (i && w >= v) {
                puts("nonmonotone");
                return 1;
            }
            if (i % 50 == 0)
                printf("%.7f %.13g\n", r, w);
            v = w;
        }
    }
    return d <= 1 || s <= 0 || c <= 0 || e >= .0015;
}
#endif
