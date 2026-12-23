"""Exact constants for the projected high modes and inner mean box."""
from fractions import Fraction as F

def require(flag):
    if not flag:
        raise ArithmeticError("band certificate failed")

nu=F(1,50)
a,b,tau=F('.002'),F('.01'),F('.2')
N=24
lam=(N+1)*b
require(tau/2-b==F('.09'))
require(tau*tau/(4*(nu-a))==F(5,9))
require(lam==F(1,4))
C=F(23)
B=F(281)
require(C*C*a>1+tau*tau)
require(B*B*2*a*b>F(22,7))

E=F('.00003')
Q=F('1e-6')
Y=F('5e-8')
delta=F(1,2**32)
M,H,P,L=10,1000,1000,23
k=140+88*L+16*L**2
require(F(27,10)**L>2**32)
cf=1/(36*nu)
require(12*delta*M*cf<Y)
mean0=cf*delta*k*M*M
mean=5+mean0+cf*delta*F(3,2)*H**2+F(3,2)*delta/nu*(P**2+E**2/lam)
mean_diff=(2*mean0+3*delta/nu*E**2/lam)/M
high=C*(Q+4*Y*E+B*E**2)
high_diff=C*(8*Y+2*B*E)
require(mean<F('5.02') and mean_diff<F('.001'))
require(high<F('2.89e-5') and high_diff<F('.389'))
require(C*(4*Y+B*E)<F('.2'))
require(C/(1-C*(4*Y+B*E))<29)
print("high image",high,"high row",high_diff)
print("mean image < 5.02, mean row < .001; conditional certificate passed")
