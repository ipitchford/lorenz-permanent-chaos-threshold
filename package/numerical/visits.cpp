// Diagnostic only. Keep both section coordinates. Estimate the density
// near the cut and the roof time without projecting the returns to a curve.
#define VISITS
#include "life.cpp"
#include <random>
#include <ctime>
int main() {
    mt19937_64 random(20261229);
    uniform_real_distribution<double> uniform(0., 1.);
    printf("# delta N exits density(+/-.1 .05 .02) mean_roof block_SE(.05) max_cut_offset\n");
    const int blocks = 32, length = 32768;
    for (double delta : {.2, .02, .0001, .00001}) {
        Map m(root() - delta, 0, 1);
        double cut[81];
        for (int i = 0; i <= 80; i++) {
            double l = -1.2, u = -.45;
            for (int j = 0; j < 38; j++) {
                double y = (l + u) / 2;
                auto z = hit(m.f(y) + (i - 40) * .01, y, m.r);
                if (z.a.x > z.a.y)
                    u = y;
                else
                    l = y;
            }
            cut[i] = (l + u) / 2;
        }
        double y = m.q + (m.p - m.q) * uniform(random), x = m.f(y);
        int count[3] = {}, exits = 0;
        double sum = 0, squares = 0, roof = 0, worst = 0;
        for (int j = 0; j < blocks; j++) {
            int old = count[1];
            for (int i = 0; i < length; i++) {
                if (abs(y - m.b) < .35) {
                    double o = x - m.f(y), p = 40 + 100 * o;
                    if (!(p >= 0 && p < 80))
                        return 1;
                    worst = max(worst, abs(o));
                    int k = int(p);
                    double d = abs(y - cut[k] - (p - k) * (cut[k + 1] - cut[k]));
                    count[0] += d < .1;
                    count[1] += d < .05;
                    count[2] += d < .02;
                }
                double t;
                auto z = fly<19>(Vec<double>{x, y, m.r - 1}, m.r, .023, (Vec<double> *)nullptr, &t);
                roof += t;
                int s = z.x > z.y ? 1 : -1;
                x = s * z.x;
                y = s * z.y;
                if (y < m.q + .02) {
                    V a = hit(-x, -y, m.r).a;
                    for (int k = 0; k < 2; k++)
                        a = hit(a.x, a.y, m.r).a;
                    if (a.y - m.p + .319816595 * (a.x - m.xp) > 0) {
                        exits++;
                        y = m.q + (m.p - m.q) * uniform(random);
                        x = m.f(y);
                    }
                }
            }
            double f = (count[1] - old) / (.1 * length);
            sum += f;
            squares += f * f;
        }
        double n = double(blocks) * length;
        double se = sqrt((squares / blocks - pow(sum / blocks, 2)) / (blocks - 1));
        printf("%.7g %.0f %d %.7g %.7g %.7g %.7g %.6g %.7g\n", delta, n, exits, count[0] / (.2 * n),
               count[1] / (.1 * n), count[2] / (.04 * n), roof / n, se, worst);
        fflush(stdout);
    }
    printf("# CPU seconds %.3f\n", double(clock()) / CLOCKS_PER_SEC);
}
