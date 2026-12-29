#pragma once
// The same nodes as in ../crisis/spline.h. The step is exactly 2^-5.
constexpr double nodes[][2] = {
#include "nodes.inc"
};
static_assert(sizeof(nodes) / sizeof(*nodes) == 353);

template <class T> T cubic(int j, T y, int k) {
    T a = nodes[j][0], b = nodes[j][1], c = nodes[j + 1][0], d = nodes[j + 1][1];
    T t = y - (-6.125 + j / 32.);
    T s = (c - a) * 32;
    T e = ((s - b) * 2 + (s - d)) * 32, f = ((b - s) + (d - s)) * 1024;
    if (k)
        return b + t * (2 * e + t * (3 * f));
    return a + t * (b + t * (e + t * f));
}
