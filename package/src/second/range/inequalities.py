"""Exact arithmetic for the passage at the origin and the covering argument, 24.058 <= r <= 24.741."""
from fractions import Fraction as Q
from math import factorial


def prove(name, gap):
    if gap <= 0:
        raise ArithmeticError(name)
    print(f"{name:<34} {float(gap):.12g}")


def main():
    b = Q(8, 3)
    r, R = Q('24.058'), Q('24.741')
    l, L = Q('10.64'), Q('10.9')
    a, c = 1+L/10, (L+11)/10-1
    m = l+11
    k, z, eta, w = map(Q, ('.31', '10.9', '.021', '.9'))
    v = z*eta
    K, H, U, V = map(Q, ('3.38', '.382', '4.4', '1.45'))
    prove("lambda lower", 81+40*r-(2*l+11)**2)
    prove("lambda upper", (2*L+11)**2-81-40*R)
    prove("k", k-10/(2*l+11))
    prove("kz", K-k*z)
    prove("k abs(x)", H-k*(1+v))
    prove("abs(Zu)", U-2*a-w*v)
    prove("abs(Zv)", V-w-2*c*v)
    prove("Z above -1.3 v^2", Q('1.3')-c-w*w/(4*(1+l/10)))
    prove("Z below 2.3 u^2", Q('2.3')-a-w*w/(4*(m/10-1)))
    prove("z decay rate bound", Q('2.68')-b-Q('1.3')*eta*v)
    prove("z ceiling", b*z-Q('2.3'))
    prove("v boundary", eta*(m-Q('2.68'))-H)
    prove("u boundary lower", l-K*(1+v)-Q('6.4'))
    prove("u boundary upper sign", 1-v)
    f = Q('.6')
    prove("unstable sector", l-K*(1+1/f)-Q('1.6'))
    prove("complement decay", m-K*(1+f))
    p, q = Q('.25'), Q('.9')
    prove("variation lower", l-K*(1+p)-H*q-6)
    prove("variation upper", Q('12.2')-L-K*p-H*q)
    prove("dv face", (6+m-K)*p-K-H*q)
    prove("dz face", (6+b)*q-U-V*p)
    i, j, g = Q('.24'), Q('.075'), Q('3.6')
    prove("A growth", l-K-b-K*i-V*j-g)
    prove("B face", (g+m-K+b)*i-K-U*j)
    prove("C face", (g+11)*j-H*(1+i))
    prove("basic passage", 51*Q('.22')/L-Q('1.02'))
    prove("strengthened passage", 56*Q('.26')/L-Q('1.33'))
    prove("flux", Q('.017')*sum(Q(41, 6)**n/factorial(n) for n in range(17))-15)
    # Cauchy disk and majorant for the positive separatrix at w=3/4.
    prove("real part lambda on disk", 81+40*(r-1)-31**2)
    prove("a1 modulus on disk", (50-9)**2-(81+40*(R+1)))
    t = Q(3, 16)
    prove("all z through launch", r-1-10*t/(1-t))
    prove("tail through degree 32", Q('2e-19')-10*t**33/(1-t))
    prove("cut bottom", Q('.86')-Q('.80134')-Q('.055')*(R-Q('24.0579'))-Q('.020'))
    prove("cut top", Q('.80134')-Q('.020')-Q('.78'))
    prove("short sides inside band", min(Q('1.165')-Q('.86'),Q('.78')-Q('.475'))-Q('.105'))
    prove("nonexiting u", Q('.138')-f*v)
    prove("separation factor", 1-Q('.138')-Q('3.6')*Q('.23'))
    prove("power prefactor", 56*Q('.25')/L-Q('1.28'))
    prove("power exponent", g/Q('12.2')-Q('.29'))
    prove("integrated gain, 100th power",
          (Q('1.28')/(Q('.71')*Q('2.25')))**100*(Q('.23')/Q('.105'))**29-1)
    prove("far left", Q('1.5')-(Q('2.25')-Q('.78')))
    prove("far right", Q('1.5')-(Q('.61')+Q('.86')))
    prove("beyond cut", Q('.78')-Q('.75'))
    prove("intermediate length gain", Q('1.8')-Q('.105')-Q('1.1')*Q('1.5'))
    prove("mesh length", 13-Q('10.88')-Q('1.36')*(R-Q('24.0579')))
    hopf = (10*(11+b)+20)/(20-(11+b))
    if hopf != Q(470, 19) or not r < hopf < R:
        raise ArithmeticError("Hopf parameter")
    print("Hopf parameter", hopf)
    print("PASS")


if __name__ == "__main__":
    main()
