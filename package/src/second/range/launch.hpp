#pragma once
#include "checks.hpp"
struct Jet {
    I x, d;
};
Jet operator+(Jet a, Jet b) { return {a.x + b.x, a.d + b.d}; }
Jet operator*(Jet a, Jet b) { return {a.x * b.x, a.d * b.x + a.x * b.d}; }
Jet operator*(Jet a, I c) { return {a.x * c, a.d * c}; }
Jet operator/(Jet a, Jet b) {
    I x = a.x / b.x;
    return {x, (a.d - b.d * x) / b.x};
}
std::pair<V, V> launch(I r) {
    Jet L{lam(r), 10 / (2 * lam(r) + 11)};
    Jet x[33]{}, y[33]{}, z[33]{};
    x[1] = {1, 0};
    y[1] = x[1] + L * dec(1, 10);
    V p{}, d{};
    I t = 1;
    for (int j = 1; j <= 32; j++) {
        if (j > 1) {
            Jet xy{}, xz{};
            for (int i = 1; i < j; i++) {
                xy = xy + x[i] * y[j - i];
                xz = xz + x[i] * z[j - i];
            }
            x[j] = xz * I(-10) / (L * I(j - 1) * (L * I(j + 1) + Jet{11, 0}));
            y[j] = x[j] * (Jet{1, 0} + L * dec(j, 10));
            z[j] = xy / (L * I(j) + Jet{beta(), 0});
        }
        t = t * .75;
        p = p + V{x[j].x, y[j].x, z[j].x} * t;
        d = d + V{x[j].d, y[j].d, z[j].d} * t;
    }
    V tail{pm(2e-19), pm(2e-19), pm(2e-19)};
    return {p + tail, d + tail};
}
