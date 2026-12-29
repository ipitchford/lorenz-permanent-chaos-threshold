"""Exact rational checks of the scalar inequalities in the text, separate from all integrations."""
import re
from fractions import Fraction as Q
from pathlib import Path

def demand(x):
    if not x: raise ArithmeticError('failed inequality')

def exp_bounds(x):
    demand(0<=x<70)
    t=s=Q(1)
    for n in range(1,161):
        t*=x/n
        s+=t
    return s,s+t*x/(161-x)
def ehi(x):return exp_bounds(x)[1]
def elo(x):return exp_bounds(x)[0]

def check():
    b=Q(8,3)
    demand(Q('.000207')*Q('1.039')**71<Q('.00314'))
    demand(Q('1.0102')**69>Q('2.01'))
    demand(Q('10.64')-Q('3.38')-b-Q('3.38')*Q('.24')-Q('1.45')*Q('.075')>Q('3.6'))
    demand(Q('10.64')-Q('3.38')*Q('1.25')-Q('.382')*Q('.9')>6)
    demand((1-Q('.138'))/Q('3.6')>Q('.23'))
    demand((Q('1.28')/Q('.71'))**100*(Q('.23')/Q('.105'))**29>Q('2.25')**100)
    demand((Q('8.46')+Q('2.25')*Q('.15'))/b<Q('3.31'))
    demand(Q('.022')*Q('3.31')<Q('.073'))
    demand((1+Q('2.64')*Q('.073'))/8<Q('.15'))
    demand(Q('.04')*(Q('.31')*Q('.65')*Q('3.31')+Q('.9')*Q('.15')+Q('2.34')*Q('.073'))+Q('.31')*Q('.65')*Q('.223')<Q('.085'))
    demand(78/Q('4.61')/ehi(Q('.085'))>Q('15.4'))
    demand(104/Q('3.55')*ehi(Q('.085'))<32)
    demand(Q('3.55')/ehi(Q('1.28'))>Q('.97'))
    demand(Q('4.61')*ehi(Q('.05'))<Q('4.86'))
    demand(Q('.304')*Q('15.4')/b/ehi(b*Q('3.36'))>Q('.0002064')/Q('.93'))
    demand(Q('.462')*32/b/elo(b*Q('4.1'))<Q('.0001334')/Q('1.30'))
    demand(Q('1.04')/elo(Q('10.64')*Q('3.36'))<Q('3.2e-16'))
    demand(Q('.14')/ehi(Q('10.66')*Q('4.1'))>Q('1e-20'))
    demand(ehi(b*Q('4.1'))/Q('15.4')<3700)
    demand(Q('104')/78*ehi(4*Q('.32')/14)*Q('.462')/Q('.304')<Q('2.24'))


def passage():
    """The passage at the origin for 24.058 <= r <= 24.741. The other interval is treated in second/inequalities.py."""
    b,l,L,k=Q(8,3),Q('10.64'),Q('10.9'),Q('.31')
    m=11+l
    a1,A1,a2,A2=1+l/10,1+L/10,m/10-1,L/10+Q('.1')
    z,h=Q('10.9'),Q('.021')
    v=h*z
    demand((2*l+11)**2<81+40*Q('24.058') and 81+40*Q('24.741')<(2*L+11)**2)
    demand(v<Q('.2289')+Q(1,10**9))
    demand(10/(2*l+11)<k and k*z<Q('3.38') and k*(1+v)<Q('.382'))
    demand(2*A1+Q('.9')*v<Q('4.4') and Q('.9')+2*A2*v<Q('1.45'))
    demand(A1+Q('.81')/(4*a2)<Q('2.3') and A2+Q('.81')/(4*a1)<Q('1.3'))
    demand(b+Q('1.3')*h*h*z<Q('2.68') and Q('2.3')<b*z)
    demand(h*(m-Q('2.68'))>k*(1+v))
    demand(l-Q('3.38')*(1+v)>Q('6.4'))
    demand(l-Q('3.38')*(1+1/Q('.6'))>Q('1.6'))
    demand(m-Q('3.38')*Q('1.6')>0)
    p,q=Q('.25'),Q('.9')
    demand(l-Q('3.38')*(1+p)-Q('.382')*q>6)
    demand(Q('3.38')-(m-Q('3.38'))*p+Q('.382')*q<6*p)
    demand(Q('4.4')+Q('1.45')*p-b*q<6*q)
    i,j,g=Q('.24'),Q('.075'),Q('3.6')
    demand(l-Q('3.38')-b-Q('3.38')*i-Q('1.45')*j>g)
    demand(Q('3.38')+(-m+Q('3.38')-b)*i+Q('4.4')*j<g*i)
    demand(Q('.382')*(1+i)-11*j<g*j)
    demand(56*Q('.25')/L>Q('1.28') and L+Q('3.38')*p+Q('.382')*q<Q('12.2') and g/Q('12.2')>Q('.29'))
    demand(Q('.6')*v<Q('.138'))
    demand(Q('1.8')-Q('.105')>Q('1.1')*Q('1.5'))
    demand(15/elo(Q(41,6))<Q('.017'))


def finite():
    """The estimate at r = 24.0578. The rows (D_P, G) are enforced by crisis/run.cpp and finite/tight.cpp."""
    b=Q(8,3)
    a=Q('.235')*Q('.65')+Q('.002')
    demand((b*Q('8.4')-a)/ehi(Q('.085'))>Q('20.4'))
    demand((b*Q('8.46')+a)*ehi(Q('.085'))<Q('24.8'))
    demand(Q('.344')*Q('20.4')/b/ehi(b*Q('3.662'))>Q('.0001834')/Q('1.214'))
    demand(Q('.385')*Q('24.8')/b/elo(b*Q('3.853'))<Q('.0001629')/Q('1.316'))
    demand(Q('1.04')/elo(Q('10.64')*Q('3.662'))<Q('1.3e-17'))
    demand(Q('.14')/ehi(Q('10.66')*Q('3.853'))>Q('1.9e-19'))
    demand(Q('2.11')*elo(Q('4.8')/2)>23)
    demand(11121+(50263+Q('.37')*6263)/Q('.304')<185000)
    demand(Q('2.6')*11121+6263/Q('.304')<50000)
    demand(11121+(283+Q('.37')*265)/Q('.304')<13000)
    demand(Q('2.6')*11121+265/Q('.304')<30000)
    demand(Q('1.01')**1500>11*240000)
    demand(Q('.462')*104*ehi(Q('8.1')*Q('4.1'))/Q('7.5')<elo(Q(40)))
    demand(120001*Q('2.6e-17')<Q('3.13e-12')<1/Q('3.19e11'))
    demand(28000+382000/Q('2.11')<240000 and 210000+Q(382000,23)<240000)
    rows=[('1.038',265),('1.071',1140),('1.588',11752),('4.097',24619),('6.116',73609),('6.025',73723),('1.958',23146),('1.074',1845),('1.010',179)]
    for l,g in rows:
        demand(Q('2.3')*g+240000/Q(l)<240000)
        demand(Q('2.6')*g+Q('.011')*200000<200000)
    demand(1-10**9*Q('3.13e-12')>=Q('.99687'))
    demand(Q('3.19e11')/2>=Q('1.595e11'))


def density():
    """The lost interval, the bounds of the passage time, and the proof of the lemma on the entrance band."""
    b,l,L,k=Q(8,3),Q('10.64'),Q('10.66'),Q('.31')
    a1,A1,A2=1+l/10,1+L/10,L/10+Q('.1')
    kz,kx,zu,zv=Q('2.64'),Q('.37'),Q('4.31'),Q('1.34')
    p,q,i,j,g=Q('.2'),Q('.65'),Q('.16'),Q('.04'),Q('4.8')
    # Distance from the cut against the passage time.
    demand(Q('7.5')/(Q('4.86')*L)>Q('.14'))
    demand(L/(Q('.97')*l)<Q('1.04'))
    # The lost interval lies near the cut, away from the ends of the entrance band.
    image=Q('.0002064')/Q('.93')
    cut=Q('.4')*Q('.028')
    demand(image<Q('.000222') and (Q('.035')-cut)/Q('4.61')-Q('.000057')>Q('.005'))
    demand(cut+Q('4.61')*Q('.000222')/Q('2.11')<Q('.012'))
    demand(L*Q('.012')+kz*(Q('.028')+Q('.012'))<Q('.235'))
    demand(Q('2.25')*Q('.012')**2<Q('.002') and Q('1.27')*Q('.028')**2<Q('.002'))
    # The part of the exit face and of the section on which finite/sharp.cpp is used.
    demand((1-Q('.99874'))/Q('7.5')<Q('.00018'))
    drift=Q('.00018')*(b*Q('.09')+Q('2.25'))
    demand(Q('.08605')-drift>Q('.085') and Q('.08606')+drift<Q('.087'))
    demand(Q('.085')-image/Q('.304')>Q('.080') and Q('.087')+image/Q('.304')<Q('.095'))
    demand(Q('.022')*Q('.095')<Q('.0022') and Q('1.6')*image<Q('.0004') and image<Q('.00025'))
    # Derivatives at the entrance: k and the rows of the change of coordinates for bivectors.
    demand(k*k*(1+A2**2)<4 and k*k*(1+A1**2)<4 and k<2)
    J=Q(263)
    demand(J==Q(5260)/20 and 2*Q(5260)*(1+i)/78<J)
    # Damping of the ratios, and the effect of the variation of the state on their equations.
    m=11+l
    demand(m-kz+b+g-zu-i*(kz+zv)>14 and 11+g-kx-j*(kz+zv)>14)
    dkz,dkx,dzu,dzv=k*q,k*(1+p),2*A1+Q('.9')*p,Q('.9')+2*A2*p
    demand(dkz*(1+i)**2+j*dzu+i*j*dzv<Q('.5'))
    demand(dkx*(1+i)+dkz*j*(1+i)+j*j*dzv<Q('.5'))
    demand(Q('.5')/(14+7)<Q('.025'))
    # The logarithm of A at fixed time.
    demand(dkz*(1+i)+j*dzv<Q('.30') and kz+zv<4)
    demand(1+Q(4,14)<Q('1.3') and (Q('.30')+4*Q('.025'))/7<Q('.058'))
    # At the exit: growth of A, du/dt along the face, dp_2/dt, then the two sums per unit of z.
    rate=L-b+j*zv
    demand(rate<Q('8.1') and (kx+kz*j)/Q('7.5')<1)
    demand(j*(11+rate)+kx*(1+i)<Q('1.2'))
    d0=78/Q('11.2')
    demand(ehi(b/2)/Q('15.4')<1)
    for r,first,second in ((3700,50000,6000),(1,20,2)):
        demand(Q('1.3')*J/d0+(Q('.058')*Q('11.2')+Q('8.1'))*r+1<J+first)
        demand(J/d0+(Q('.025')*Q('11.2')+Q('1.2'))*r<J+second)
    # Determinant of the flight from the face, and the derivative in the incoming slope.
    demand((A1+A2)*Q('11.2')/10/elo(Q(41,3)*Q('.57'))/Q('.304')**2<1)
    demand((Q('2.24')-1)/(Q('1.60')-Q('.56'))<Q('1.2'))
    demand(78*Q('.304')/Q('11.2')>Q('2.11'))
    demand((Q('1.2')+Q('.011')/2-Q('.5'))*200000<142000)


def wide_curve(y,r):
    """The reference curve of range/sweep.cpp at a rational point, from the binary coefficients, without rounding."""
    text=(Path(__file__).resolve().parent/'range/shape.h').read_text(encoding='utf-8')
    A=[[Q(float.fromhex(x)) for x in row.split(',')] for row in re.findall(r'^\{(.*)\},$',text,re.M)]
    demand(len(A)==99)
    d=r-Q('24.0579')
    v=y+Q(float('.601'))*d
    j=(v+Q(25,4))*8//1
    demand(0<=j<98)
    s=v-(Q(j,8)-Q(25,4))
    t=8*s
    total=Q(0)
    for k in range(3):
        a,b1,c,d1=A[j][2*k],A[j][2*k+1],A[j+1][2*k],A[j+1][2*k+1]
        e=8*(c-a)
        f,h=3*e-2*b1-d1,b1+d1-2*e
        total+=d**k*(a+s*(b1+t*(f+t*h)))
    return total


def cycle():
    """The hit p of the cycle and its stable curve: numbers used in Sections 2, 3, 5 and 9."""
    K,M=Q('.319816595'),Q('.5914')
    Y=Q('4.79264157')
    # Tangent multiplier from the determinant; the stable curve at the centre, from the coarse residual.
    demand(1/elo(Q(41,3)*Q('.67714'))/Q('1.02774')<Q('.000094'))
    centre=Q('3.1e-8')*Q('1.001')/Q('.02774')
    demand(centre<Q('1.2e-6'))
    demand(Q('1.2e-6')+Q('2.6')*Q('.0001')+Q('.01')*Q('.002')<Q('.00031'))
    # The stable curve stays in the upper band; an orbit beyond it stays above 4.791, and above 4.795 in the corridor.
    reach=Q('.32')*Q('.002')+Q('.00031')
    demand(Y-reach>Q('4.791') and Y+reach<Q('4.795'))
    demand(Q('1.039')*Q('.00511')+Q('.00031')<Q('.0057'))
    b=Q(8,3)
    demand(Q('7.8413')**2<b*Q('23.0578') and b*Q('23.0579')<Q('7.84144')**2)
    demand(Q('7.8413')-(Q('7.84144')-Y)*(1-Q('.0015'))>Q('4.795'))
    # At r = 24.058 the cycle lies above the line F = u_top and has a small offset in the wide strip.
    r=Q('24.058')
    demand(Q('1.9')*Q('.0001')-Q('1.2e-6')-Q('.001')*Q('.0000111')>Q('.000188'))
    demand(Q('.85')*Q('.0001')/(1+K*M)<Q('.000072'))
    low,high=wide_curve(Q('4.79236'),r),wide_curve(Q('4.79293'),r)
    demand(Q('6.108231')<low<Q('6.108232') and Q('6.108568')<high<Q('6.108569'))
    demand(high-Q('6.10821')<Q('.00036') and Q('6.10857')-low<Q('.00036'))


def exponent():
    """3(sqrt(81+40r)-11)/16 at the two ends of the interval for the critical parameter."""
    side=lambda g:(16*Q(g)/3+11)**2
    demand(side('3.9938255089731')<81+40*Q('24.057900388010'))
    demand(81+40*Q('24.057900388011')<side('3.9938255089733'))
    demand(side('3.99382550891')<81+40*Q('24.0579003875'))
    demand(81+40*Q('24.0579003885')<side('3.99382550904'))


if __name__=='__main__':
    check()
    exponent()
    passage()
    finite()
    density()
    cycle()
    print('ALL SCALAR INEQUALITIES HOLD')
