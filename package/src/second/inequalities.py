"""Rational bounds on the local passage and the chart transitions."""
from fractions import Fraction as F
from math import factorial


def positive(label, x):
    if x <= 0:
        raise ArithmeticError(label)
    print(label, float(x))


def exp_lower(x):
    return sum(x**i/factorial(i) for i in range(17))


def exp_upper(x):
    return exp_lower(x) + x**17 / factorial(17) / (1-x/18)


b = F(8, 3)
l, L = F('10.64'), F('10.66')
m, M = 11+l, 11+L
k = F('.31')
a, c = 1+L/10, M/10-1
r, R = F('24.0578'), F('24.0580')
positive('lambda lower test', 81+40*r-(2*l+11)**2)
positive('lambda upper test', (2*L+11)**2-81-40*R)
positive('Hurwitz slack', (11+b)*(10+R)-20*(R-1))
positive('k slack', k-10/(2*l+11))
z, h, w = F('8.5'), F('.022'), F('.9')
v = h*z
G, J, U, V = map(F, ('2.64', '.37', '4.31', '1.34'))
positive('kz slack', G-k*z)
positive('kx slack', J-k*(1+v))
positive('Zu slack', U-2*a-w*v)
positive('Zv slack', V-w-2*c*v)
positive('xy upper slack', F('2.25')-a-w*w/(4*(m/10-1)))
positive('xy lower slack', F('1.27')-c-w*w/(4*(1+l/10)))
positive('z lower slack', F('2.68')-b-F('1.27')*h*h*z)
positive('z upper face slack', b*z-F('2.25'))
positive('v face slack', h*(m-F('2.68'))-k*(1+v))
positive('exit speed lower slack', l-G*(1+v)-F('7.5'))
positive('exit speed upper slack', F('11.2')-L)
positive('v forcing slack', F('.5')-G*v)
positive('residence slack', 1-(F('.131')+F('.5')/L)*exp_upper(L*F('.15')))
d = F('2.25')/b
positive('exit z slack', F('6.5')-d-(z-d)/exp_lower(b*F('.15')))
positive('u sector rate above 1', l-G*(1+1/F('.4'))-1)
positive('v decay for |u| <= .4 |v|', m-G*F('1.4'))
p, q = F('.2'), F('.65')
positive('variation rate above 7', l-G-G*p-J*q-7)
positive('dv face slack', (7+m-G)*p-G-J*q)
positive('dz face slack', (7+b)*q-U-V*p)
i, j, g = F('.16'), F('.04'), F('4.8')
positive('area rate above 4.8', l-G-b-G*i-V*j-g)
positive('B face slack', (g+m-G+b)*i-G-U*j)
positive('C face slack', (g+11)*j-J*(1+i))
positive('B ratio damping', m-G+b+g-U-i*(G+V))
positive('C ratio damping', 11+g-J-j*(G+V))
positive('local expansion above 2.11', 78*F('.304')/F('11.2')-F('2.11'))
positive('flux slack', F('.011')-10/exp_lower(F(41, 6)))
positive('wide graph slack', F('.00031')-F('.00000094')-F('2.6')/10000-F('.01')*F('.002'))
positive('cap y slack', F('4.79264157')-F('4.791')-F('.00031')-F('.32')*F('.00053'))
positive('transition overshoot slack', F('.0057')-F('.00511')*F('1.039')-F('.00031'))
print('PASS')
