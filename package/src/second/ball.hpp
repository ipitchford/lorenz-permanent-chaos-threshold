#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <stdexcept>
#include <vector>
using std::abs;
using std::array;
using std::max;
using std::min;

inline void need(bool ok, const char *why) {
    if (!ok)
        throw std::runtime_error(why);
}
inline void env() {
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double) == 8);
    volatile double a = std::numeric_limits<double>::min(), b = a / 2;
    need(b > 0 && b * 2 == a && std::fegetround() == FE_TONEAREST, "binary64 environment");
}
inline void finite_run() {
    need(!std::fetestexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW), "FP exception");
}
// Ball error allowances, in units of RN roundoff. Include absolute
// slack for gradual underflow. All radii must be nonnegative.
constexpr double eps = 0x1p-53, tiny = 1e-290;
inline double pad(double x) { return (1 + 16 * eps) * x + tiny; }
struct I {
    double c, r;
    I(double x = 0) : c(x), r(0) {}
    I(double x, double e) : c(x), r(e) {}
    double mag() const { return (abs(c) + r) * (1 + 4 * eps) + tiny; }
    double lo() const {
        double t = c - r;
        return t - (2 * eps * abs(t) + tiny);
    }
    double hi() const {
        double t = c + r;
        return t + (2 * eps * abs(t) + tiny);
    }
};
inline I hull(double l, double h) {
    need(l <= h && std::isfinite(l) && std::isfinite(h), "bad interval");
    double c = (l + h) * .5;
    return {c, pad(max(c - l, h - c))};
}
inline I operator-(I a) { return {-a.c, a.r}; }
inline I operator+(I a, I b) {
    double c = a.c + b.c;
    return {c, pad(a.r + b.r + abs(c) * (2 * eps))};
}
inline I operator-(I a, I b) { return a + (-b); }
inline I operator*(I a, I b) {
    double c = a.c * b.c;
    return {c, pad((abs(a.c) + a.r) * b.r + abs(b.c) * a.r + abs(c) * (2 * eps))};
}
inline I operator/(I a, I b) {
    need(abs(b.c) - b.r > 1e-50 && abs(b.c) < 1e50, "unsafe divisor");
    double t = 1 / b.c;
    return a * I(t, pad(abs(t) * (b.r / (abs(b.c) - b.r) + 2 * eps)));
}
inline I sqroot(I a) {
    need(a.lo() > 0, "square root");
    double t = sqrt(a.c);
    return I(t, pad(a.r / (t + sqrt(a.lo())) + abs(t) * (2 * eps)));
}
inline I wide(I a, I b) { return hull(min(a.lo(), b.lo()), max(a.hi(), b.hi())); }
inline I common(I a, I b) { return hull(max(a.lo(), b.lo()), min(a.hi(), b.hi())); }
inline I pm(double d) { return I(0, d); }
inline I dec(int m, int n = 10000) { return I(m) / n; }
inline I R() { return I(240579) / 10000 + pm((I(1) / 10000).hi()); }
inline I beta() { return I(8) / 3; }
inline I lam(I r) { return (sqroot(81 + 40 * r) - 11) / 2; }
inline void show(const char *name, I w) { printf(" %s[%.13g,%.13g]", name, w.lo(), w.hi()); }

using V = array<I, 3>;
using Mat = array<V, 3>; // columns
inline V operator+(V a, V b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
inline V operator-(V a, V b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
inline V operator*(V a, I s) { return {a[0] * s, a[1] * s, a[2] * s}; }
inline I dot(V a, V b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
inline V cross(V a, V b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
inline V mid(V v) { return {v[0].c, v[1].c, v[2].c}; }
inline double norm(V a) { return max({a[0].mag(), a[1].mag(), a[2].mag()}); }
inline Mat eye() { return {V{1, 0, 0}, V{0, 1, 0}, V{0, 0, 1}}; }
inline V mv(const Mat &m, V v) { return m[0] * v[0] + m[1] * v[1] + m[2] * v[2]; }
inline Mat mm(const Mat &m, const Mat &n) { return {mv(m, n[0]), mv(m, n[1]), mv(m, n[2])}; }
inline V unit(V v) {
    v = mid(v);
    double s = sqrt(dot(v, v).c);
    need(s > 1e-16, "frame");
    return mid(v * (1 / s));
}
inline Mat frame(const Mat &p) {
    V a = unit(p[0]), c = unit(cross(a, p[1]));
    return {a, unit(cross(c, a)), c};
}
inline Mat inverse(const Mat &p) {
    V a = cross(p[1], p[2]), b = cross(p[2], p[0]), c = cross(p[0], p[1]);
    I t = 1 / dot(p[0], a);
    Mat out;
    for (int j = 0; j < 3; j++)
        out[j] = V{a[j], b[j], c[j]} * t;
    return out;
}
