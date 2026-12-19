"""Rational arithmetic checks for the pipe mode exclusion constants."""
from fractions import Fraction as F
from math import comb, factorial

if not __debug__:
    raise RuntimeError('run without -O')
for ell, lam in [(0,F(23,4)),(2,F(26))]:
    coeff = [(-lam/4)**j*factorial(ell)/(factorial(j)*factorial(ell+j)) for j in range(8)]
    bern = [sum(coeff[j]*F(comb(i,j),comb(7,j)) for j in range(i+1)) for i in range(8)]
    print(ell, min(bern))
    assert min(bern)>0
assert 4*F(314,100)**2 > 39
assert 2*39/(F(4,23)+F(1,26)) > 19**2
t = F(69,190)
assert 2*t*(1+t)<1 and 2*t*F(5,4)<1
assert 4**2*(1+F(271,100))<8**2
assert 2*8*F(1,20)<1
