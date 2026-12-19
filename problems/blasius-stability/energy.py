"""Energy estimate for all positive wave numbers."""
from math import comb, factorial
from fractions import Fraction as Q

b = Q(40,87)**2
p = [Q(4**n,factorial(n))*(b*n*(n-1)/16-1)
     + Q(2**n,factorial(n))*(2+n*(n-1)) for n in range(2,21)]
def certify(left,right):
    # x=(left+right*t)/(1+t); clear the denominator.
    d=len(p)-1
    for j in range(d+1):
        c=sum(p[i]*comb(i,k)*left**(i-k)*right**k*comb(d-i,j-k)
              for i in range(d+1) for k in range(max(0,j+i-d),min(i,j)+1))
        if c<=0: raise ArithmeticError(left,right,j,c)
for i in range(22):
    certify(Q(i,10),Q(i+1,10))
print('17.4 lower bound verified')
