"""High precision first hits and gap signs. Requires python-flint."""
from time import process_time
from flint import arb as B, arb_poly as Poly, ctx
ctx.prec = 405
ctx.threads = 1
b = B(8)/3
h = B(1)/64
N = 66


def require(ok, where):
    if not ok:
        raise ArithmeticError(where)


def launch(r):
    L = ((81+40*r).sqrt()-11)/2
    x, y, z = [B(0), B(1)], [B(0), 1+L/10], [B(0), B(0)]
    for n in range(2, 146):
        x.append(-10*sum(x[i]*z[n-i] for i in range(1, n)) /
                 ((n-1)*L*((n+1)*L+11)))
        y.append((1+n*L/10)*x[n])
        z.append(sum(x[i]*y[n-i] for i in range(1, n))/(n*L+b))
    w = B(3)/4
    return [sum(c*w**i for i, c in enumerate(v)) +
            B(0, 10*(w/4)**146/(1-w/4)) for v in (x, y, z)]


def step(p, r):
    # Finite Picard iterations, with no convergence assumption. Prove
    # the result afterwards from a bound on the differential residual.
    a = [Poly([v.mid()]) for v in p]
    w = a

    def rhs(x, y, z):
        return (10*(y-x), x*(r-z)-y, x*y-z*b)

    for _ in range(44):
        w = [v+f.truncate(N).integral()*h for v, f in zip(a, rhs(*w))]
    t = B(0.5, 0.5)
    defect = sum((v.derivative()-f*h)(t).abs_upper() for v, f in zip(w, rhs(*w)))
    x, y, z = [v(t) for v in w]
    # Infinity-norm logarithmic derivative on a unit neighbourhood.
    L = max(((r-z).abs_upper()+x.abs_upper()+1).upper(),
            (x.abs_upper()+y.abs_upper()+2).upper())
    err = ((max(v.rad() for v in p)+defect)*(h*L).exp()).abs_upper()
    require(err < 1, 'Picard defect')

    def pos(u):
        return [v(u)+B(0, err) for v in w]
    return pos


def hit(p, r, initial=True):
    level = r-1
    above = False
    for n in range(90):
        pos = step(p, r)
        t = B(0.5, 0.5)
        x, y, z = pos(t)
        q = pos(B(1))
        if z.overlaps(level):
            speed = x*y-b*z
            if speed < 0:
                if initial and n == 0:
                    require(q[2] < level, 'initial crossing')
                elif q[2] < level:
                    require(above and p[2] > level, 'unbracketed hit')
                    for _ in range(9):
                        x, y, z = pos(t)
                        t = t.intersection(t.mid()-(pos(t.mid())[2]-level)/(h*(x*y-b*z)))
                        require(0 <= t.mid() <= 1, 'Newton midpoint')
                    x, y, _ = pos(t)
                    return [x, y, level]
                else:
                    require(q[2] > level, 'ambiguous hit')
            else:
                require(speed > 0, 'orientation')
        if q[2] > level:
            above = True
        p = q
    raise ArithmeticError('no hit')


X, Y, K, M = map(B, [6.10838796, 4.79264157, .319816595, .5914])


def chart(x, y, z):
    u = (y-Y+K*(x-X))/(1+M*K)
    return x-X-M*u, u


def local(s, u, r):
    # Evaluate at exact midpoints, then apply the verified chart derivative
    # bounds in cycle.cpp to enclose the missing displacement.
    x = X+s.mid()+M*u.mid()
    y = Y-K*s.mid()+u.mid()
    a, b1 = chart(*hit([x, y, r-1], r))
    return (a+B(0, B('.00137')*s.rad()+B('.00261')*u.rad()),
            b1+B(0, B('.000848')*s.rad()+B('1.03093')*u.rad()))


def check(s, u):
    require(abs(s) < B('.00075') and abs(u) < B('.00045'), 'chart domain')


def sign(rho, expected):
    r = B(rho)
    require(r > B('24.0578') and r < B('24.0580'), 'parameter')
    x, y, z = hit(launch(r), r, False)
    s, u = chart(*hit([-x, -y, z], r))
    check(s, u)
    print(rho, 'A', s.str(20), u.str(20), flush=True)
    for _ in range(3):
        s, u = local(s, u, r)
        check(s, u)
    t, v = local(s, u, r)
    check(t, v)
    L = B('1.02774').union(B('1.03093'))
    d = (v-u+B(0, '.001')*(t-s))/((L-1)*L**3)
    print('k', (v-u).str(14), 'D endpoints', d.lower().str(12), d.upper().str(12), 'signed lower',
          (d*expected).lower().str(12), flush=True)
    require(expected*d > 0, 'gap sign')


if __name__ == '__main__':
    start = process_time()
    sign('24.0579003875', 1)
    sign('24.0579003885', -1)
    sign('24.057900388010', 1)
    sign('24.057900388011', -1)
    lo, hi = B('24.057900388010'), B('24.057900388011')
    gamma = 3*((81+40*lo.union(hi)).sqrt()-11)/16
    require(gamma > B('3.99382550891') and gamma < B('3.99382550904'), 'gamma')
    print('gamma',gamma.str(18))
    print('PASS CPU seconds', process_time()-start)
