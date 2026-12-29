// Numerical experiment. Compile with -I<...> -L<...> -lmpfr -lgmp.
#include "float.cpp"
#include <boost/multiprecision/mpfr.hpp>
using Real = boost::multiprecision::number<boost::multiprecision::mpfr_float_backend<42>,
                                           boost::multiprecision::et_off>;
struct Map {
    double r, p, xp, q, xq, b, shift, skew;
    double f(double y) {
        double t = (y - q) / (p - q);
        return curve(y) + (xp - curve(p)) * t + (xq - curve(q)) * (1 - t) + shift * t * (1 - t);
    }
    double reduce(V z) {
        double y = z.y;
        for (int i = 0; i < 4; i++) {
            double k = .319816595 * pow((y - q) / (p - q), skew);
            y = z.y + k * (z.x - f(y));
        }
        return y;
    }
    Map(double rho, double off, double power) : r(rho), shift(off), skew(power) {
        // Solve the full 2D fixed point, then a linearized stable-cap pullback
        // through a local approximation of the tip image arc.
        p = 4.79264157;
        xp = 6.10838796;
        for (int j = 0; j < 9; j++) {
            J a = hit(xp, p, r, 0), w = hit(xp, p, r, 1);
            double A = w.b.x - a.b.x - 1, B = a.b.x, C = w.b.y - a.b.y, D = a.b.y - 1;
            double u = xp - a.a.x, v = p - a.a.y;
            xp += (u * D - v * B) / (A * D - B * C);
            p += (v * A - u * C) / (A * D - B * C);
        }
        V t = tip(r);
        q = t.y;
        for (int j = 0; j < 7; j++) {
            xq = t.x + curve(q) - curve(t.y);
            auto a = hit(-xq, -q, r, curve(q, 1));
            double factor = 1;
            for (int i = 0; i < 2; i++) {
                factor *= a.b.y;
                a = hit(a.a.x, a.a.y, r, a.b.x / a.b.y);
            }
            double err = a.a.y - p + .319816595 * (a.a.x - xp);
            q += err / (factor * (a.b.y + .319816595 * a.b.x));
        }
        double lo = -1.2, hi = -.45;
        for (int j = 0; j < 40; j++) {
            b = (lo + hi) / 2;
            V z = hit(f(b), b, r).a;
            if (z.x > z.y)
                hi = b;
            else
                lo = b;
        }
    }
    void holes(double &left, double &right, double step) {
        using T = Real;
        const T h = step, R = r;
        auto point = [&](T y) -> Vec<T> {
            T t = (y - q) / (p - q);
            return {curve(y) + T(xp - curve(p)) * t + T(xq - curve(q)) * (1 - t) +
                        shift * t * (1 - t),
                    y, R - 1};
        };
        T Y = b;
        // Solve x(2.6)=0, well into the stable tail. Compare with a later cut.
        for (int j = 0; j < 4; j++) {
            Vec<T> a[44], v[44];
            a[0] = point(Y);
            v[0] = {curve(Y, 1) +
                        (xp - curve(p) - xq + curve(q) + shift * (1 - 2 * (Y - q) / (p - q))) /
                            (p - q),
                    1, 0};
            int count = int((step < .02 ? 2.85 : 2.6) / step);
            for (int i = 0; i < count; i++) {
                jet<43>(a, v, R, h);
                a[0] = val<43>(a, T(1));
                v[0] = val<43>(v, T(1));
            }
            Y -= a[0].x / v[0].x;
        }
        b = double(Y);
        V t = tip(r);
        for (int s : {-1, 1}) {
            // Root finding by secants in log distance, without prescribing a power.
            double l = log(1e-8), u = l - 4, g = 0, err = 0;
            for (int j = 0; j < 10; j++) {
                double w = j ? u : l;
                auto z = fly<43>(point(Y + s * exp(T(w))), R, h);
                // Resolve the cap by two additional returns from the first
                // cycle-band point. Correct the target ordinate off the arc.
                double x = s * double(z.x), y = s * double(z.y);
                J a = hit(-x, -y, r, 1.5);
                double factor = 1;
                for (int i = 0; i < 2; i++) {
                    factor *= a.b.y;
                    a = hit(a.a.x, a.a.y, r, a.b.x / a.b.y);
                }
                double residual = (a.a.y - p + .319816595 * (a.a.x - xp)) /
                                  (factor * (a.b.y + .319816595 * a.b.x));
                if (abs(y - q) > .15 * (q - t.y))
                    residual = 0;
                double e = log((y - t.y) / (q + residual - t.y));
                err = e;
                if (abs(e) < 2e-8) {
                    u = w;
                    break;
                }
                if (j) {
                    u = w - e * (w - l) / (e - g);
                    l = w;
                }
                g = e;
            }
            if (!(abs(err) < 2e-7)) {
                fprintf(stderr, "hole solve failed %g\n", err);
                exit(3);
            }
            (s > 0 ? right : left) = exp(u);
        }
    }
    // Ulam projection by conservative preimage lengths. Restart uniformly on loss.
    double mean(int n, double left, double right, int samples) {
        struct Edge {
            int i, j;
            double w;
        };
        vector<Edge> edges;
        double dy = (p - q) / n;
        for (int s : {-1, 1}) {
            double end = s > 0 ? p : q;
            vector<double> x{b}, y{tip(r).y};
            for (int i = 1; i <= samples; i++) {
                double a = b + (end - b) * pow(i / double(samples), 4);
                if (abs(a - b) < 1e-10)
                    continue;
                V w = hit(f(a), a, r).a;
                x.push_back(a);
                y.push_back(reduce({s * w.x, s * w.y, 0}));
                if (y.back() <= y[y.size() - 2])
                    exit(4);
            }
            size_t k = 1;
            double a = b + s * (s > 0 ? right : left);
            for (int j = 0; j < n; j++) {
                double target = q + (j + 1) * dy;
                while (k + 1 < y.size() && y[k] < target)
                    k++;
                double c = j == n - 1 ? end
                                      : x[k - 1] + (x[k] - x[k - 1]) * (target - y[k - 1]) /
                                                       (y[k] - y[k - 1]);
                if (s * (c - a) < -1e-12)
                    exit(9);
                double lo = (min(a, c) - q) / dy, hi = (max(a, c) - q) / dy;
                for (int i = max(0, int(lo)); i < n && i < hi; i++)
                    edges.push_back({i, j, min(hi, i + 1.) - max(lo, double(i))});
                a = c;
            }
        }
        vector<double> w(n, 1.), z(n);
        double prob = 0;
        for (int j = 0; j < 4000; j++) {
            double loss = 0;
            for (int i = max(0, int((b - left - q) / dy));
                 i <= min(n - 1, int((b + right - q) / dy)); i++) {
                double lo = q + i * dy - b, hi = q + (i + 1) * dy - b;
                loss += w[i] * max(0., min(right, hi) - max(-left, lo));
            }
            prob = loss / (p - q);
            fill(z.begin(), z.end(), prob);
            for (auto e : edges)
                z[e.j] += e.w * w[e.i];
            double mass = 0, err = 0;
            for (double a : z)
                mass += a;
            if (!(abs(mass / n - 1) < 1e-9 && prob > 0))
                exit(8);
            for (int i = 0; i < n; i++) {
                z[i] *= n / mass;
                err = max(err, abs(z[i] - w[i]));
            }
            w.swap(z);
            if (err < 1e-12)
                return 1 / prob;
        }
        exit(5);
    }
};
#ifndef VISITS
int main(int argc, char **argv) {
    double star = root(), last = 0, delta = 0;
    int k = argc > 1 ? atoi(argv[1]) : 0;
    printf("# delta left right mean1 mean2 secant exponent\n");
    for (double d :
         {.2, .1, .05, .02, .01, .005, .002, .001, .0005, .0002, .0001, .00005, .00002, .00001}) {
        Map m(star - d, k == 2 ? .0008 : 0, k == 2 ? 3 : 1);
        double l, u;
        m.holes(l, u, k == 1 ? .015625 : .021);
        double a = m.mean(2048, l, u, 4096), b = m.mean(8192, l, u, 12288);
        printf("%.6g %.10g %.10g %.10g %.10g %.9g\n", d, l, u, a, b,
               last ? log(b / last) / log(delta / d) : 0);
        last = b;
        delta = d;
        fflush(stdout);
    }
}
#endif
