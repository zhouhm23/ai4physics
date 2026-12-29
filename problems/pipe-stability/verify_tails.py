#!/usr/bin/env python3
"""Exact rational enclosure of the omitted Frobenius tails in axisym.py and energy.py.

The majorant coefficients are nonnegative and nondecreasing in |k| and |p|,
so the corner (|k|, |p|) = (K, P) bounds each parameter rectangle.
Every stored coefficient is rounded upward, retaining at least 96 significant bits.
"""
from fractions import Fraction as F
import sys

PREC = 400
if not __debug__:
    raise RuntimeError('run without -O')


def up(x):
    x = F(x)
    assert x >= 0
    if x == 0:
        return x
    shift = 96 - (x.numerator.bit_length() - x.denominator.bit_length())
    if shift >= 0:
        num, den = divmod(x.numerator << shift, x.denominator)
        return F(num + bool(den), 1 << shift)
    else:
        num, den = divmod(x.numerator, x.denominator << (-shift))
        return F((num + bool(den)) << (-shift))


def axis(kind, K, P, N):
    U, W, R = [F(0)], [F(int(kind == 'A'))], [F(int(kind == 'B'))]
    U[0] = W[0] / 2
    for j in range(N):
        src = F(0) if j == 0 else P * K * U[j - 1]
        if kind == 'A':
            axial = K*K*W[j] + src + K*R[j]
        else:
            axial = K*K*W[j] + src + R[j]
        w = up(axial / (4*(j+1)**2))
        W.append(w)
        U.append(up(w / (2*(j+2))))
        m = j + 1
        radu = 4*m*(m+1)*U[m] + K*K*U[m-1]
        rad = K*radu + P*W[m-1] if kind == 'A' else K*K*radu + P*K*W[m-1]
        R.append(up(rad / (2*m)))
    return U, W, R


def nonaxis(n, K, P, N):
    U, V, W, R = [[F(1)] for _ in range(4)]
    W.append(up((K*R[0] + P*U[0] + K*K*W[0]) / (4*(n+1))))
    alpha = 2*n
    U.append(up((n*R[0] + K*K*V[0] + F(alpha, n)*K*W[0]) / (4*(n+1))))
    V.append(up(K/n*W[0] + F(n+2, n)*U[1]))
    R.append(F(0))  # placeholder; actual R[j] computed at the next index
    for j in range(2, N + 1):
        alpha = (n - 1 + 2*j)**2 - n*n - 1
        A11 = F(alpha*(n + 2*j), n) + 2*n
        A12 = F(n)
        A21 = F(alpha + 2*(n + 2*j))
        A22 = F(n + 2*j - 2)
        det = A11*A22 - A12*A21
        assert det == F(16*j*(j-1)*(j+n)*(j+n-1), n) and det > 0
        rt = K*K*V[j-1] + alpha*(K/n)*W[j-1]
        rr = K*K*U[j-1] + P*W[j-2] + 2*K*W[j-1]
        u = up((rt*A22 + A12*rr) / det)
        p = up((A11*rr + rt*A21) / det)
        v = up(K/n*W[j-1] + F(n + 2*j, n)*u)
        w = up((K*p + P*U[j-1] + K*K*W[j-1]) / (4*j*(n+j)))
        R[j-1] = p
        R.append(F(0))
        U.append(u); V.append(v); W.append(w)
    return U, V, W, R


def bounds_nonaxis(n, K, P, J0, q):
    """Return map from (a,b,c), old scaled weights, to new unscaled bounds."""
    eta = F(J0 - 1, J0)**2
    J = F(J0)

    def step(a, b, c):
        prev = 1/q
        prev2 = 1/(q*q)
        # U_{l} <= C q^l a/l ; 1/(j-1) <= 2/j, but we only need U <= C q^l a/(J0-1)
        uprev = prev*a/(J-1)
        vp = prev*b
        wp, wp2 = prev*c, prev2*c

        # j*U_j
        au = (n*K*K/(8*eta*J*(J+n))*vp
              + K/(2*eta)*wp
              + n*n/(16*eta*J*(J+n)**2)*(K*K*uprev + P*wp2 + 2*K*wp))
        # V_j, using (n+2j)/n * U_j <= (2+n/J0)/n * (j U_j)
        bv = K/n*wp + (2 + F(n, J))/n*au
        pressure = (F(9)/(16*eta*J)*(K*K*uprev + P*wp2 + 2*K*wp)
                    + F(3*n, 8)/ (eta*J*(J+n))*K*K*vp
                    + F(3*K, 2)/eta*wp)
        cw = (K*pressure + P*uprev + K*K*wp)/(4*J*(J+n))
        return au, bv, cw, pressure
    return step


def bound_axis(kind, K, P):
    r = F(1, 2)
    q = F(1)
    rho = q*r*r
    JSER, N = 36, 64
    U, W, R = axis(kind, K, P, N)
    d, e = (K, P) if kind == 'A' else (K*K, P*K)
    c = K if kind == 'A' else F(1)
    # Find a fixed weight for the pressure majorant.
    chosen = None
    for beta in [F(1), F(2), F(5), F(10), F(20), F(30), F(50), F(100),
                 F(200), F(500), F(1000), F(2000), F(5000)]:
        J = N + 1
        aw = (K*K + P*K/(q*2*(J-1)) + c*beta)/(4*J*J)
        ap = d*aw + (d*K*K/(2*J) + e)/(2*J)
        if aw <= q and ap <= beta*q:
            chosen = beta
            break
    if chosen is None:
        raise AssertionError(('no beta', kind))
    beta = chosen
    M = up(max(W[N-1]*q, W[N], R[N]/beta))
    tail = F(0); dt = F(0)
    for j in range(JSER+1, N+1):
        tail += U[j]*r**(2*j+1) + (W[j]+R[j])*r**(2*j)
        dt += U[j]*(2*j+1)*r**(2*j) + W[j]*(2*j)*r**(2*j-1)
    # For t >= 1, j=N+t: W_j <= M q^t, R_j <= beta M q^t,
    # U_j = W_j/(2(j+1)) <= W_j; r**(2*j+1) <= r**(2*j).
    base = r**(2*N)
    s0 = sum_geometric(rho)
    s1 = sum_linear(rho)
    amp = 2 + beta
    tail += amp*M*base*s0
    # powers <= 2j+1 = (2N+1)+2t. Divide by r: r**(2j-1) = r**(2j)/r.
    dt += 2*M*base/r*((2*N+1)*s0 + 2*s1)
    return tail, dt


def bound_nonaxis(n, K, P):
    r = F(1, 2)
    q = F(1)
    rho = q*r*r

    JSER, N = 32, 56
    U, V, W, R = nonaxis(n, K, P, N)
    J0 = N+1
    step = bounds_nonaxis(n, K, P, J0, q)
    weights = None
    a, b, c = F(10), F(10) + F(30,n), F(1)
    eps = F(1, 1000)
    for _ in range(100):
        au, bv, cw, pr = step(a, b, c)
        if au <= q*a and bv <= q*b and cw <= q*c:
            weights = (a, b, c)
            break
        na = max(F(1), up(au*2 + eps))
        nb = max(F(1), up(bv*2 + eps))
        nc = max(F(1), up(cw*2 + eps))
        if (na, nb, nc) == (a, b, c):
            weights = (a, b, c)
            break
        # monotone update
        a, b, c = max(a, na), max(b, nb), max(c, nc)
        if max(a, b, c) > 10**12:
            break
    assert weights is not None, ('no weights', n, float(a), float(b), float(c))
    a, b, c = weights
    au, bv, cw, pr = step(a, b, c)
    assert au <= q*a and bv <= q*b and cw <= q*c
    C = F(0)
    for l in (N-1, N):
        f = q**(N-l)
        C = max(C, U[l]*l*f/a, V[l]*f/b, W[l]*f/c)
    C = up(C)
    tail = dt = F(0)
    for j in range(JSER+1, N+1):
        pu, pz = n-1+2*j, n+2*j
        tail += (U[j]+V[j])*r**pu + (W[j]+R[j])*r**pz
        dt += (U[j]+V[j])*pu*r**(pu-1) + W[j]*pz*r**(pz-1)
    # W/R indexing: R[N] is unknown, included in infinite tail.
    s0, s1 = sum_geometric(rho), sum_linear(rho)
    # For j >= N+1:
    # R_j is produced when computing index j+1 >= J0+1,
    # hence R_j <= C q^(j+1-N) * pr.
    # R_N <= C q * pr, and R_N * r**(n+2N).
    tail += C*q*pr*r**(n+2*N)
    base = C*r**(n-1+2*N)
    # U_j <= C q^(j-N) a ; powers: pu = n-1+2j, pz=pu+1.
    amp = a + b + r*(c + q*pr)
    tail += base*amp*s0
    damp = 2*(a+b+r*c)
    # derivative powers <= n+2j <= (n+2N)+2t
    dt += base*damp/r*((n+2*N)*s0 + 2*s1)
    return tail, dt


def main():
    for kind in ('A', 'B'):
        t, d = bound_axis(kind, F(13), F(150))
        print(f'axis {kind}: tail <= {float(t):.6e}, derivative tail <= {float(d):.6e}')
        assert t < F(1, 10**18) and d < F(1, 10**16)
    for n in range(1, 9):
        t, d = bound_nonaxis(n, F(9), F(78))
        print(f'n={n}: tail <= {float(t):.6e}, derivative tail <= {float(d):.6e}')
        assert t < F(1, 10**18) and d < F(1, 10**16)
    print('global bounds verified with exact rational arithmetic')


def sum_geometric(rho):
    return rho/(1-rho)


def sum_linear(rho):
    return rho/(1-rho)**2


if __name__ == '__main__':
    main()
