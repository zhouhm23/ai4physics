"""Sufficient tail inequalities only. No simulation data are read here."""
from fractions import Fraction as Q

def check(x):
    if not x:
        raise ArithmeticError("tail estimate failed")

nu, delta = Q(1,50), Q(1,2**32)
# pi > 3, sqrt(2) < 3/2, log(1/delta) < 23
check(Q(27,10)**23 > 2**32)
c = 1/(36*nu)
L, M, H, P = 23, 10, 1000, 1000
radius = Q(3,10**5)
lam = 32768//2
root = 128
check(root**2 == lam)
check(Q(27,10)**24 > 10**10)
check(Q(27,10)**8 > 2800)
q = Q(1,10**6)
K = 140+88*L+16*L**2
Y = c*12*delta*M
mean_self = c*delta*K*M*M
mean_outer = c*delta*Q(3,2)*H**2
mean_time = Q(3,2)*delta/nu*(P**2+radius**2/lam)
mean_image = 5+mean_self+mean_outer+mean_time
mean_row = (2*mean_self+3*delta/nu*radius**2/lam)/M
check(mean_image < Q('5.02'))
check(mean_row < Q('.001'))
check(Y < Q('5e-8'))
a = 10*2*(4+Y)/root
b = 1/(nu*root)
high_image = 10*q+a*radius+b*radius**2
high_row = a+2*b*radius+20*Y/root
check(high_image < Q('2.88e-5'))
check(high_row < Q('.626'))
check(radius/2800 < Q('1.08e-8'))
check(radius/(2800*root) < Q('8.4e-11'))
check(radius**2/(lam*2800**2) < Q('7.1e-21'))
print("mean image < 5.02, normalized row < 0.001")
print("temporal image < 2.88e-5, normalized row < 0.626")
print("unweighted energy tail < 1.08e-8, velocity L2 tail < 8.4e-11")
