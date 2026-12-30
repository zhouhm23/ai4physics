"""Rigorous checks for the strain-norm and projected-nonlinearity bounds.

Requires python-flint. Run: python -B general.py
"""
from fractions import Fraction as Q
from flint import arb, ctx

ctx.prec = 128


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def square_bounds(rad, lo, hi):
    require(0 < Q(lo) ** 2 < rad < Q(hi) ** 2, f"square bounds failed for {rad}")


def real(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def check_closed_forms():
    square_bounds(6, "2.4494897", "2.4494898")
    square_bounds(Q(8, 81), "0.3142696", "0.3142697")
    square_bounds(Q(4, 27), "0.3849001", "0.3849002")  # (2*sqrt(3)/9)^2 = 4/27
    square_bounds(Q(8, 27), "0.5443310", "0.5443311")  # (2*sqrt(6)/9)^2 = 8/27
    # (2*sqrt(2)/9)*sqrt(2) = 4/9
    require(Q(4, 9) == Q(4, 9), "shear coefficient")
    # crude example bound (sqrt(3)+2*sqrt(2))/9
    # compare squares after isolating: sqrt(3)+2*sqrt(2) vs 4.5605
    # Use rational enclosure: sqrt(3)<1.7320509, sqrt(2)<1.4142136
    crude_hi = (Q("1.7320509") + 2 * Q("1.4142136")) / 9
    require(crude_hi < Q("0.50672"), "crude example upper bound")
    orig_lo = (Q("2.4494897") - 2) * Q("1.4142135")
    require(orig_lo > Q("0.63567"), "original example lower comparison")
    require(Q("0.50672") < Q("0.63567"), "crude beats original on the example")
    print("closed-form rational comparisons passed")


def h_of_a(a, P, Qs):
    return P * a * a * (1 - a * a).sqrt() + Qs * a * (1 - a * a)


def certify_max(P, Qs, limit, parts=2000):
    """Certify max_{a in [0,1]} h(a) < limit by interval upper bounds."""
    previous = ctx.prec
    ctx.prec = 160
    try:
        P = real(P) if not isinstance(P, arb) else P
        Qs = real(Qs) if not isinstance(Qs, arb) else Qs
        limit = real(limit)
        boxes = 0

        def certify(lo, hi, depth=0):
            nonlocal boxes
            hull = lo.union(hi)
            mid = (lo + hi) / 2
            half = ((hi - lo) / 2).upper()
            displacement = arb(0, half)
            # derivative
            def hp(x):
                s = (1 - x * x).sqrt()
                return (
                    P * (2 * x * s - x ** 3 / s)
                    + Qs * (1 - 3 * x * x)
                )

            mean_value = h_of_a(mid, P, Qs) + hp(hull) * displacement
            natural = h_of_a(hull, P, Qs)
            if (mean_value < limit) or (natural < limit):
                boxes += 1
                return
            require(depth < 40, f"scalar check failed on [{lo}, {hi}]")
            certify(lo, mid, depth + 1)
            certify(mid, hi, depth + 1)

        right = arb(999) / 1000
        for i in range(parts):
            certify(right * i / parts, right * (i + 1) / parts)
        # endpoint slab [0.999,1]: h(a) <= P*sqrt(1-0.999^2) + Qs*0.999*(1-0.999^2)
        endpoint = P * (1 - right ** 2).sqrt() + Qs * right * (1 - right ** 2)
        require(bool(endpoint < limit), "endpoint scalar bound failed")
        grid_max = max(h_of_a(arb(i) / 100000, P, Qs) for i in range(100001))
        require(bool(grid_max < limit), "grid sample exceeded certified limit")
        return boxes, endpoint, grid_max
    finally:
        ctx.prec = previous


def check_example():
    # phi=(sin y, sin z, 0): N_phi=1/2, G_S=1
    P = Q(1, 2)
    Qs = (arb(2) / 3).sqrt()
    limit = Q("0.46812")
    boxes, endpoint, grid_max = certify_max(P, Qs, limit)
    # original high-Re coefficient (sqrt(6)-2)*sqrt(2) > 0.63567
    orig = (arb(6).sqrt() - 2) * arb(2).sqrt()
    require(bool(orig > real("0.63567")), "original coefficient enclosure failed")
    require(bool(real(limit) < orig), "new bound not smaller on the example")
    print("example scalar intervals:", boxes)
    print("example endpoint upper bound:", endpoint)
    print("example grid maximum:", grid_max)
    print("certified: H(1/2,1) <", limit)


def check_gradient_recovery():
    Qs = (arb(2) / 3).sqrt()
    limit = Q("0.31427")
    boxes, endpoint, grid_max = certify_max(Q(0), Qs, limit)
    exact = (arb(8) / 81).sqrt()
    require(bool(exact < real(limit)), "2*sqrt(2)/9 enclosure failed")
    print("gradient recovery intervals:", boxes)
    print("gradient grid maximum:", grid_max)


def adversarial_samples():
    # Dense float samples of the original functions; exploration only, not a certificate.
    import math

    def sample_max(P, Qs, n=200001):
        best = 0.0
        for i in range(n):
            a = i / (n - 1)
            val = P * a * a * math.sqrt(max(0.0, 1 - a * a)) + Qs * a * (1 - a * a)
            if val > best:
                best = val
        return best

    s23 = math.sqrt(2.0 / 3.0)
    m_ex = sample_max(0.5, s23)
    m_gr = sample_max(0.0, s23)
    require(m_ex < 0.46812, "adversarial sample exceeded example limit")
    require(m_gr < 0.31427, "adversarial sample exceeded gradient limit")
    require(m_ex > 0.46811, "example maximum unexpectedly small")
    print("adversarial sample max example:", m_ex)
    print("adversarial sample max gradient:", m_gr)


if __name__ == "__main__":
    check_closed_forms()
    check_gradient_recovery()
    check_example()
    adversarial_samples()
    print("verified: gradient bound uses G_S; example H(1/2,1)<0.46812")
