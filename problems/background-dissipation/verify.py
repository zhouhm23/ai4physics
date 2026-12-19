"""Exact checks of polynomial and scalar estimates in APPROACHES.md."""
from fractions import Fraction as Q

def check(condition):
    if not condition:
        raise ArithmeticError("certificate failed")

# Machin formula with alternating remainders
def atan(x):
    a = sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(10))
    return a, a+x**21/21

a, b = atan(Q(1,5))
c, d = atan(Q(1,239))
l, u = Q('3.14159'), Q('3.14160')
check(l < 16*a-4*d < 16*b-4*c < u)
check(Q('9.93')*Q('.85')*u < 27)
check(10*l*l > Q('9.93')**2)
check(Q('.671')**2 < l**4/216 < u**4/216 < Q('.672')**2)
check(l**4/96 > 1 and u**4/32 < Q('1.75')**2 and u**4/96 < Q('1.008')**2)

def residual(x):
    p, h = 402+95*x, 770+750*x+50*x*x
    return (10**6+1000*(4*x-1)*p-190000*x*(1-x)
            -x*(1-x)*p*p-h*h)

# Two polynomials of degree <=4 agreeing at five points are identical.
for x in range(5):
    check(residual(x) == 5100+6396*x+15724*x**2-7645*x**3+6525*x**4)
check(15724 > 7645)

rows = [(1000,'.1','10.055','.25'), (2000,'.08','10.09','.15'),
        (8000,'.05','10.142','0'), (100000,'.022','10.19','-.10'),
        (1000000,'.01','10.21','-.14')]
for m, zmax, tmin, dcoef in rows:
    s,z,t,correction = Q(1,m),Q(zmax),Q(tmin),Q(dcoef)
    check(s <= z**3)
    H = 1+Q('9.93')*s*Q('1.57')
    check(H*u**2/6 < Q('1.7'))
    check(2*(H+27*s*z)**2 < Q('2.1'))
    check(Q('9.93')*Q('1.03')-Q('1.7')*z >= t)
    D = 1+t*s
    U = Q('.672') + max(0,correction)*s
    check(5*s*Q('1.75') < 1)
    check(3*Q('.578')**2>1)
    check(Q('1.578')*D*u**2+Q('1.75')*(Q('2.1')*z+5*U) < 22)
    rhs = D*u**2/3 + Q('1.008')*(Q('2.1')*z+5*U) + Q(22**2,8)*s
    lhs = t*Q('.671') + min(D*correction,correction)
    print(m, "strict margin divided by s exceeds", (lhs-rhs)*1000//1, "/ 1000")
    check(lhs-rhs > Q('.001'))
check(Q('.25')**25*2000**7 < Q('2.158')**25)
check(Q('.15')**25*8000**7 < Q('2.158')**25)
