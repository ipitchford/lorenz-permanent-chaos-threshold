#include "domains.hpp"
int main() {
    env();
    I y(-.80134336, .0300000001);
    I x = curve(y) + pm(.001500001), m = curve(y, 1);
    show("x", x);
    show("slope", m);
    puts("");
    need((x - I(2.43630)).mag() < .04 && m.lo() > .56 && m.hi() < 1.6, "central join");
    finite_run();
    puts("PASS");
}
