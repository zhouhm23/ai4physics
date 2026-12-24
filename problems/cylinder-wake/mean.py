"""Exterior Oseen cylinder at Re_D=100. All certified comparisons use Arb balls."""
from flint import arb as A, arb_mat as M, ctx

ctx.prec = 640
N = 180
a = A(25)
q = a/2
p = [q**j/A.fac_ui(j) for j in range(N+2)]
K = [a.bessel_k(j) for j in range(N+2)]
ratio = [K[j+1]/K[j] for j in range(N+1)]
I = range(N+1)

def check(b):
    if not b:
        raise ArithmeticError("enclosure failed")

# Bounds for tails beginning at N+1. The ratios of both majorants
# p_n and (n+2)*p_n are < 1/10 from here on.
check(q.exp() < 300000 and a.exp() < 10**11)
check((q+2)*q.exp() < 4000000)
check(10*q*(N+4) < (N+2)*(N+3))
check(2*p[N+1] < A('2e-133'))
check(2*(N+3)*p[N+1] < A('4e-131'))
eps = A('1e-120')
check(q*(A('2e-133')*4000000 + A('4e-131')*300000) < eps)
check(2*a < 2*(N+1) and 2*A.pi()/a < 1)
check(2/K[N+1] < A('2e-130'))
bound = 10**22
check(2*eps*bound < 1)
for parity in (-1,1):
    mat = M([[(i==j) + parity*(-1)**i*q*p[i]*p[j]*ratio[j]/(i+j+1)
              for j in I] for i in I])
    inv = mat.inv()
    for i in I:
        check(sum(abs(inv[i,j]) for j in I) < bound)
        check(sum(abs(inv[j,i]) for j in I) < bound)
    print("Certified finite inverse, parity", parity)

# Real part of the boundary data in complex Fourier coordinates.
# The last inverse is for parity +1. Compute the dual functional.
w = M([[2*A.pi()/a/K[j] for j in I]]) * inv
check(sum(abs(w[0,j]) for j in I) < 3*10**11)
werr = 2*bound*(eps*3*10**11 + A('2e-130'))
h = [sum((-1)**l*p[l]*w[0,j+l] for l in range(N+1-j)) for j in I]
check(sum(map(abs,h)) < 2*10**6)
g = [sum((-1)**l*p[l]*h[i-l] for l in range(max(0,i-N),min(i,N)+1))
     for i in range(2*N+1)]
error = werr*10**11 + A('2e-133')*2*10**6
check(error < A("1e-74"))
check(sum(abs(x)**2 for x in g).sqrt()+error < A("4.043"))
lower = A("2.68707727328910977026588817654538512820009172735818508063316677776")
check(lower < g[0]-error and g[0]+error < lower+A('1e-65'))
check(50*(g[0]+error) < A('11.592')**2)
print("Linear Oseen drag, infinite tail included:",(g[0]+A(0,error.upper())).str(69))
print("Boundary dual norm < 4.043; stress-to-drag norm < 11.592")
