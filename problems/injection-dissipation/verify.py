"""Exact rational certificate for the weighted Fourier kernel and bound."""
from fractions import Fraction as F
from math import isqrt

# r(x)^2 = [(1-exp(-2x)) (1-(1+2x+2x^2)exp(-2x))]/(8x^2)
# r(x) <= (b/a) r(a) for a <= x <= b by its integral representation.
S = 10**9
def upper(x):
    if x == 0:
        return 0
    term = total = F(1)
    for j in range(1, 67+1):
        term *= -2*x/j
        total += term
    assert total > 0
    u = (1-total)*(1-(1+2*x+2*x*x)*total)/(8*x*x)
    return isqrt((u*S*S).numerator//(u*S*S).denominator)+1

# t=k*delta. For t<=1/2, average r(ts) <= t/(2 sqrt(3)).
# For t>=7, average <= 3/(sqrt(8)*t).
# Geometric variation in t and s is controlled by r(x)/x decreasing.
# At t=j/m and s=i/n cache r(j*i/(mn)) via lower gridpoint x=l/p.
# Use r(x) <= x/sqrt(3) for small x.
P, M, N = 2000, 500, 1000
table = [upper(F(l,P)) for l in range(7*P+1)]
def bound(j):
    total = 0
    for i in range(N):
        # s in [i/N, (i+1)/N], t in [j/M, (j+1)/M].
        l = j*i*P//(M*N)
        b = (j+1)*(i+1)
        u = (578*S*b + 1000*M*N-1)//(1000*M*N)
        if l:
            d = M*N*l
            u = min(u, (table[l]*P*b + d-1)//d)
        weight = 3*(2*i+1)*N - 2*(3*i*i+3*i+1)
        total += weight*u
    return F(total,N**3*S)

if not __debug__:
    raise RuntimeError("Run without -O")
c = F(171,1000)
middle = max(bound(j) for j in range(M//2,7*M))
assert F(578,1000)**2 > F(1,3)
assert max(F(1,48),F(9,392),middle**2) < c**2
delta = F(44,10000)
assert (70*delta)**2 / 3 < F(2,11)**2
assert c*(1+4/(70*(1-2*delta))) < F(2,11)
assert F(44,12)*F(2,11) == F(2,3)
x = F(22,7*90)
assert x/(1-x*x/2) < F(35,1000)
eps = F(3,176) + F(99,20)*F(35,1000)**2
assert eps < F(2311,100000)
assert 8*eps**2 < F(66,1000)**2
print("middle", middle)
print("epsilon <=", eps, "< 0.02311; reduction > 93.4%")
