"""Exact end-point arithmetic. No floating point or third-party libraries."""
from fractions import Fraction as Q
from math import factorial

def check(condition):
    if not condition:
        raise ArithmeticError("certificate failed")

t = Q('.543671')
def series(parity, n):
    return sum((-1)**j*t**(2*j+parity)/factorial(2*j+parity)
               for j in range(n+1))
sin_lo, sin_hi = series(1,5),series(1,4)
cos_lo, cos_hi = series(0,5),series(0,4)
check(cos_lo > 0 and sin_lo > Q('.60443')*cos_hi)
a = Q('.66273')
check(sin_hi < cos_lo*t*(1+a*(1-a)/2))
K = Q('1.03457')
check(2*sin_hi < K)
F = Q('1.3268')
b = Q('.79')
check(b*b < K)
P = F**4/4-(1+b*b/2)*F*F+2*b*F-b*b+b**4/(6*K)
check(P > Q('.00001'))
check(F**3-(2+b*b)*F+2*b > 0)
check(3*F*F > 2+b*b)
check(F*F/2 == Q('.88019912'))
print("Certified endpoint comparisons: 0.66273 < H/h < 0.88019912")

# Uniform upper bound including regular waves. Units 10^-12 for square roots.
from math import isqrt
def lower_root(x):
    return Q(isqrt(x.numerator*10**24//x.denominator),10**12)

a, b, K, L = Q('.894'), Q('.78'), Q('1.08'), Q('2.5')
Fmax=Q('1.3451')
check(4*(Q('.60443')**2*(1-1/L)**2+1/L**2)<K**2)
check(Fmax**2/2-a<Q('.011'))
check(2-2*a-2*b/Fmax+b*b<0)
check(K*L*Q('.011')<b*b and b*b/K<1)
def gap(j):
    u,v=Q(j,100000),Q(j+1,100000)
    V=2*(a+u)*(1-a)+a*a-2*b*lower_root(2*(a+u))+b*b*(1+a)
    t=L*v
    I=b**4/(6*K)-b*b*t+4*b*t*lower_root(K*t)/3-K*t**2/2
    return I-V
margin=min(map(gap,range(1100)))
print('Uniform height < 0.894, margin at least', margin)
check(margin>Q('.00024'))
