#pragma once
// Each pair is a value and an ordinate derivative. The three pairs
// multiply 1, d and d^2 respectively.
constexpr double nodes[][6] = {
#include "nodes.inc"
};
static_assert(sizeof(nodes) / sizeof(*nodes) == 99);
constexpr double X0 = 6.10838796, Y0 = 4.79264157, K = .319816595, M = .5914;
template <class T> struct Shape {
    T x, y, r; // value, partial y, partial r
};
template <class T> Shape<T> spline(int j, T v, T d) {
    T t = v - (-6.25 + j / 8.);
    T p[3], q[3];
    for (int i = 0; i < 3; ++i) {
        T a = nodes[j][2 * i], b = nodes[j][2 * i + 1];
        T c = nodes[j + 1][2 * i], e = nodes[j + 1][2 * i + 1];
        T sec = (c - a) * 8;
        T h = ((sec - b) * 2 + (sec - e)) * 8;
        T k = ((b - sec) + (e - sec)) * 64;
        p[i] = a + t * (b + t * (h + t * k));
        q[i] = b + t * (2 * h + t * (3 * k));
    }
    T y = q[0] + d * (q[1] + d * q[2]);
    return {p[0] + d * (p[1] + d * p[2]), y, p[1] + 2 * d * p[2] + .601 * y};
}
