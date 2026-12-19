"""Rational certificates for the high-Re coefficients and support estimates."""
from fractions import Fraction as Q

def check(ok):
    if not ok:
        raise ArithmeticError("certificate failed")

def square_bounds(rad, lo, hi):
    check(0 < Q(lo)**2 < rad < Q(hi)**2)

square_bounds(6, '2.4494897', '2.4494898')
square_bounds(Q(8,81), '.3142696', '.3142697')
square_bounds(Q(2,3), '.8164965', '.8164966')
square_bounds(Q(1,3), '.5773502', '.5773503')
square_bounds(Q(1,54), '.1360827', '.1360828')
e = Q(1,50)
b = 1-e
check(Q(56,3)*e <= b/2)
check(Q(3,2)*Q(32,3)==16)
c = Q(7,2)*e
check(6*(2*b*c+c*c) < b*b)
# Linear perturbation of the cubic around a=1/sqrt(3).
Amin = b*Q('.8164965')
Lmax = e*(Q('.5773503')+Q('.1360828'))
upper = (b*Q('.3142697') + Lmax*Q('.8164966')/3
         + Lmax**2/(8*Amin*Q('.5773502')))
check(upper < Q('.31193'))
check(1+9*e**2 < Q('1.002')**2)
print("ABC high-Re coefficient below", Q('.31193'))
print("upper bound in millionths, rounded out:", -((-upper*10**6)//1))
