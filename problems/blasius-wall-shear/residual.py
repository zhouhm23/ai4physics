"""Blasius wall shear via an integer polynomial residual certificate."""
from flint import fmpz, fmpz_poly
from math import isqrt
from pathlib import Path

M, T, N = 4, 70, 1090
S = fmpz(10)**1080
D = 10**1024


def norm(poly):
    return sum(abs(c) for c in poly.coeffs())


def step(u0, v0, w0, error):
    u, v, w = [u0], [v0], [w0]
    for k in range(N):
        d = M*(k+1)
        product = sum(a*b for a, b in zip(u, reversed(w)))
        u.append(v[k]//d)
        v.append(w[k]//d)
        w.append((-product)//(2*d*S))
    U, V, W = map(fmpz_poly, (u, v, w))
    r1 = norm(M*U.derivative() - V)
    r2 = norm(M*V.derivative() - W)
    r3 = norm((2*M*S)*W.derivative() + U*W)
    residual = max(r1, r2, (r3+2*S-1)//(2*S))
    bound = (M*error + residual + M-2)//(M-1)
    if bound >= S:
        raise ArithmeticError("Bootstrap failed")
    return sum(u), sum(v), sum(w), bound


def solve():
    state = fmpz(0), fmpz(0), S, fmpz(0)
    for i in range(M*T):
        state = step(*state)

    u, v, w, e = state
    if min(u-e, v-e, w+e) <= 0:
        raise ArithmeticError("Invalid endpoint")
    tail = (2*S*(w+e)+u-e-1)//(u-e)
    return map(int, (v-e, v+e+tail, e, tail))


if __name__ == "__main__":
    a, b, e, tail = solve()
    target = D**2*int(S)**3
    q = isqrt(target//b**3)
    print("endpoint and tail numerators", e, tail)
    if not q**2*b**3 < target < (q+1)**2*a**3:
        raise ArithmeticError("Insufficient enclosure")
    digits = Path(__file__).with_name("digits.txt").read_text(encoding="ascii")
    if str(q) != "".join(digits.split()) or len(str(q)) != 1024:
        raise ArithmeticError("Digit mismatch")
    print("Verified both strict bounds and all 1024 digits.")
