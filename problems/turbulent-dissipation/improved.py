"""Rigorous verification for the improved ABC dissipation bound.

Requires python-flint. Run: python -B improved.py
"""
from fractions import Fraction as Q
from math import factorial
import itertools
from flint import arb, ctx, fmpq, fmpq_mpoly_ctx

ctx.prec = 96

def require(condition, message):
    if not condition:
        raise ArithmeticError(message)

def rational(x):
    x = Q(x)
    return fmpq(x.numerator, x.denominator)

def real(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator

def interval(lo, hi):
    return real(lo).union(real(hi))

ETA = Q(3, 50)
BB = Q(471, 500)
CC = Q(21, 100)
DD = Q(-9, 100)
M2 = Q(74, 125)

def check_pointwise():
    eta, B, C, D = map(real, (ETA, BB, CC, DD))
    pi = arb.pi()
    stack = [(Q(0), Q(1), Q(0), Q(1), 0)]
    leaves = 0
    while stack:
        a, b, c, d, depth = stack.pop()
        gamma = pi * interval(a, b)
        t = pi * (interval(c, d) - real(Q(1, 2))) / 2
        gm = pi * real((a + b) / 2)
        tm = pi * (real((c + d) / 2) - real(Q(1, 2))) / 2

        xm = gm.cos() ** 2
        center = (B + C * xm + D * xm ** 2
                  - (2 * tm).cos()
                  - eta * (2 * gm + 6 * tm).cos())
        x = gamma.cos() ** 2
        dg = -(C + 2 * D * x) * (2 * gamma).sin() + 2 * eta * (2 * gamma + 6 * t).sin()
        dt = 2 * (2 * t).sin() + 6 * eta * (2 * gamma + 6 * t).sin()
        bound = center + dg * (gamma - gm) + dt * (t - tm)
        if bound > 0:
            leaves += 1
            continue
        require(depth < 24, f"pointwise check failed: {(a, b, c, d, bound)}")
        mu, mv = (a + b) / 2, (c + d) / 2
        if depth % 2 == 0:
            stack.extend([(a, mu, c, d, depth + 1), (mu, b, c, d, depth + 1)])
        else:
            stack.extend([(a, b, c, mv, depth + 1), (a, b, mv, d, depth + 1)])
    return leaves

PCTX = fmpq_mpoly_ctx.get(("x", "y", "z"))
p = list(PCTX.gens())

def bernstein_coefficients(poly, n):
    out = {}
    for a in range(n + 1):
        for b in range(n - a + 1):
            out[(a, b, n - a - b)] = Q(0)
    for mon, co in poly.to_dict().items():
        a, b, c = map(int, mon)
        require(a + b + c == n, "nonhomogeneous polynomial")
        out[(a, b, c)] = Q(str(co)) * Q(
            factorial(a) * factorial(b) * factorial(c), factorial(n)
        )
    return out

def subdivide(poly):
    h = fmpq(1, 2)
    zero = fmpq(0)
    one = fmpq(1)
    A = (one, zero, zero)
    B = (zero, one, zero)
    C = (zero, zero, one)
    AB = (h, h, zero)
    BC = (zero, h, h)
    CA = (h, zero, h)
    for vertices in [(A, AB, CA), (AB, B, BC), (CA, BC, C), (AB, BC, CA)]:
        maps = []
        for k in range(3):
            expr = 0 * p[0]
            for j in range(3):
                expr += vertices[j][k] * p[j]
            maps.append(expr)
        yield poly.compose(*maps)

def check_aggregation():
    h = sum(p, 0 * p[0])
    d = [h - v for v in p]
    N = []
    for i in range(3):
        j, l = (i + 1) % 3, (i + 2) % 3
        diff = (p[j] - p[l]) ** 2
        N.append(
            rational(BB) * d[i] ** 4
            + rational(CC) * diff * d[i] ** 2
            + rational(DD) * diff ** 2
        )
    poly = rational(M2) * h ** 2 * (d[0] * d[1] * d[2]) ** 8
    for i in range(3):
        j, l = (i + 1) % 3, (i + 2) % 3
        poly -= p[i] * d[i] * N[i] ** 2 * (d[j] * d[l]) ** 8

    n = poly.total_degree()
    stack = [(poly, 0)]
    leaves = 0
    while stack:
        cur, depth = stack.pop()
        if min(bernstein_coefficients(cur, n).values()) >= 0:
            leaves += 1
            continue
        require(depth < 8, "aggregation check failed")
        stack.extend((child, depth + 1) for child in subdivide(cur))
    return leaves

def check_mixed():
    # Gaussian rational arithmetic. Coordinates are ordered (i,j,l).
    def add(a, b):
        return (a[0] + b[0], a[1] + b[1])

    def scale(s, a):
        return (s * a[0], s * a[1])

    def sq(a):
        return a[0] ** 2 + a[1] ** 2

    zero = (Q(0), Q(0))
    for case in ("A", "B"):
        total = Q(0)
        for sigma, tau in itertools.product((-1, 1), repeat=2):
            if case == "A":
                k = [3 * tau, sigma, 0]
                v = [zero, (Q(-sigma * tau, 3), Q(0)), (Q(0), Q(-sigma, 4))]
            else:
                k = [3 * tau, 0, sigma]
                v = [zero, (Q(0), Q(-tau, 4)), (Q(1, 3), Q(0))]
            dot = zero
            for kk, vv in zip(k, v):
                dot = add(dot, scale(kk, vv))
            projected = [
                add(vv, scale(Q(-kk, 10), dot))
                for kk, vv in zip(k, v)
            ]
            total += sum(sq(vv) for vv in projected)
        require(total == Q(13, 20), "mixed Fourier norm mismatch")

    # Two ordered directions per unordered pair, and max pair sum = 1/3.
    require(2 * Q(13, 20) * Q(1, 3) == Q(13, 30), "mixed constant mismatch")

def check_scalar():
    previous = ctx.prec
    ctx.prec = 200
    try:
        M = (arb(74) / 125).sqrt()
        T = arb(3) / 50 * (arb(13) / 30).sqrt()
        limit = arb(30705) / 100000

        def g(a):
            return M * a * (1 - a * a) + T * a * a * (1 - a * a).sqrt()

        def dg(a):
            s = (1 - a * a).sqrt()
            return M * (1 - 3 * a * a) + T * (2 * a * s - a ** 3 / s)

        boxes = 0

        def certify(lo, hi, depth=0):
            nonlocal boxes
            hull = lo.union(hi)
            require(bool(hull.contains(lo)) and bool(hull.contains(hi)),
                    "scalar interval hull failed")
            mid = (lo + hi) / 2
            half = ((hi - lo) / 2).upper()
            displacement = arb(0, half)
            require(bool(displacement.contains(half)) and bool(displacement.contains(-half)),
                    "scalar displacement ball failed")
            mean_value = g(mid) + dg(hull) * displacement
            if (mean_value < limit) or (g(hull) < limit):
                boxes += 1
                return
            require(depth < 40, f"scalar check failed on [{lo}, {hi}]")
            certify(lo, mid, depth + 1)
            certify(mid, hi, depth + 1)

        # [0, 0.999] in 999 equal parts; derivative form is used only for a < 1.
        right = arb(999) / 1000
        parts = 999
        for i in range(parts):
            certify(right * i / parts, right * (i + 1) / parts)

        # On [0.999, 1], a(1-a^2) is decreasing and a^2 sqrt(1-a^2) <= sqrt(1-0.999^2).
        require(bool(right > (arb(1) / 3).sqrt()), "endpoint monotonicity failed")
        endpoint = M * right * (1 - right ** 2) + T * (1 - right ** 2).sqrt()
        require(bool(endpoint < limit), "endpoint scalar bound failed")

        require(1 + 9 * ETA ** 2 < Q(1017, 1000) ** 2, "viscosity check failed")
        comparisons = [
            (Q("0.30970"), Q("1.008"), Q(34, 10)),
            (Q("0.31193"), Q("1.002"), Q(31, 10)),
        ]
        target = Q(30705, 100000)
        for old, viscous, threshold in comparisons:
            require(target < old, "leading constant comparison failed")
            require(
                (Q("1.017") - viscous) / (old - target) < threshold,
                "threshold comparison failed",
            )
        grid_max = max(g(arb(i) / 100000) for i in range(100001))
        return boxes, endpoint, grid_max
    finally:
        ctx.prec = previous

if __name__ == "__main__":
    print("pointwise intervals:", check_pointwise())
    print("aggregation triangles:", check_aggregation())
    check_mixed()
    print("mixed Fourier norms: passed")
    boxes, endpoint, grid_max = check_scalar()
    print("scalar intervals:", boxes)
    print("endpoint upper bound:", endpoint)
    print("grid maximum:", grid_max)
    print("verified: beta < 0.30705 + 1.017/R")
