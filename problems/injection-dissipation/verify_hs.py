"""Problem 4: rigorous dissipation bound via Hilbert-Schmidt operator norm
and truncated two-exponential background layer.
Run without -O. Requires python-flint."""
from fractions import Fraction as Q
from flint import arb, ctx
import time

if not __debug__:
    raise RuntimeError("run without -O")

ctx.prec = 128

def arb_q(frac: Q) -> arb:
    return arb(frac.numerator) / arb(frac.denominator)

def F_interval(t: arb, ks: list[arb], ws: list[arb]) -> arb:
    """Exact rational expression for ||T_b(P_tilde)||_HS^2(t) on [0, inf).
    Every term is strictly positive for t > 0 (no subtractions)."""
    total = arb(0)
    for i in range(len(ks)):
        for j in range(len(ks)):
            A = ks[i] + ks[j]
            B = ks[j]
            coef = ws[i] * ws[j] * ks[i] * ks[j]
            A2t = A + 2 * t
            A4t = A + 4 * t
            B2t = B + 2 * t
            term1 = (8 * (2 * A * A + 11 * A * t + 16 * t * t)) / (
                A * (A2t ** 3) * (A4t ** 3) * B2t
            )
            term2 = (2 * (3 * A + 8 * t)) / (
                A * (A2t ** 2) * (A4t ** 2) * (B2t ** 2)
            )
            total += coef * (term1 + term2)
    return (t * t) * total

def F_small_upper(t0: arb, ks: list[arb], ws: list[arb]) -> arb:
    """Rigorous upper bound for F(t) on all t in (0, t0]."""
    total = arb(0)
    for i in range(len(ks)):
        for j in range(len(ks)):
            A = ks[i] + ks[j]
            B = ks[j]
            coef = ws[i] * ws[j] * ks[i] * ks[j]
            term1 = (8 * (2 * A * A + 11 * A * t0 + 16 * t0 * t0)) / ((A ** 7) * B)
            term2 = (2 * (3 * A + 8 * t0)) / ((A ** 5) * (B ** 2))
            total += coef * (term1 + term2)
    return (t0 * t0) * total

def F_large_upper(Tmax: arb, ks: list[arb], ws: list[arb]) -> arb:
    """Rigorous upper bound for F(t) on all t >= Tmax."""
    total = arb(0)
    for i in range(len(ks)):
        for j in range(len(ks)):
            A = ks[i] + ks[j]
            coef = ws[i] * ws[j] * ks[i] * ks[j]
            num1 = 8 * (2 * A * A / (Tmax * Tmax) + 11 * A / Tmax + 16)
            term1 = num1 / (1024 * A * (Tmax ** 3))
            num2 = 2 * (3 * A / Tmax + 8)
            term2 = num2 / (256 * A * (Tmax ** 3))
            total += coef * (term1 + term2)
    return total

def verify_interval(a_q: Q, b_q: Q, ks, ws, delta_max, gamma2, depth=0, max_depth=16):
    """Rigorous interval verification on [a_q, b_q], bisecting if wrapping overlaps gamma2."""
    a = arb_q(a_q)
    b = arb_q(b_q)
    mid = (a + b) / arb(2)
    rad = (b - a) / arb(2)
    T = arb(mid, rad)
    assert a in T and b in T

    Ft = F_interval(T, ks, ws)
    wf_a = arb(1) + (arb(4) * delta_max) / (a * (arb(1) - arb(2) * delta_max))
    wf = wf_a.min(arb(2))
    lhs = Ft * (wf * wf)

    if lhs < gamma2:
        return 1, float((lhs / gamma2).upper()), float(mid)

    # Check if the midpoint itself already violates gamma2 (fail fast)
    if depth >= max_depth:
        raise AssertionError(f"interval [{a_q}, {b_q}] failed at max_depth={max_depth}: {lhs} vs {gamma2}")

    m_q = (a_q + b_q) / 2
    c1, r1, p1 = verify_interval(a_q, m_q, ks, ws, delta_max, gamma2, depth + 1, max_depth)
    c2, r2, p2 = verify_interval(m_q, b_q, ks, ws, delta_max, gamma2, depth + 1, max_depth)
    if r1 >= r2:
        return c1 + c2, r1, p1
    return c1 + c2, r2, p2

def main():
    start = time.time()

    # Exact rational parameters
    k1_q = Q(7, 2)
    k2_q = Q(40, 1)
    c1_q = Q(3, 50)
    c2_q = Q(47, 50)
    assert c1_q > 0 and c2_q > 0 and c1_q + c2_q == 1

    d_q = Q(797, 1)
    lam_q = Q(223, 100)
    Rmin_q = Q(10000, 1)
    delta_max_q = d_q / Rmin_q
    assert 0 < delta_max_q < Q(1, 2)

    ks = [arb_q(k1_q), arb_q(k2_q)]
    cs = [arb_q(c1_q), arb_q(c2_q)]
    es = [(-k).exp() for k in ks]
    ws = [cs[i] / (arb(1) - es[i]) for i in range(2)]

    # Exact I1 = (1/2) int_0^1 p(s)^2 ds and I0 = (1/2) int_0^1 h(s)^2 ds
    I1 = arb(0)
    for i in range(2):
        for j in range(2):
            K = ks[i] + ks[j]
            I1 += ws[i] * ws[j] * ks[i] * ks[j] * (arb(1) - (-K).exp()) / K
    I1 *= arb(1) / arb(2)

    C0 = ws[0] * es[0] + ws[1] * es[1]
    I0_sum = arb(0)
    for i in range(2):
        for j in range(2):
            K = ks[i] + ks[j]
            I0_sum += ws[i] * ws[j] * (arb(1) - (-K).exp()) / K
    I0_lin = arb(0)
    for i in range(2):
        I0_lin += ws[i] * (arb(1) - es[i]) / ks[i]
    I0 = (I0_sum - 2 * C0 * I0_lin + C0 * C0) / arb(2)

    # Allowed threshold gamma = 4*(1 - 1/lam)/d
    d = arb_q(d_q)
    lam = arb_q(lam_q)
    delta_max = arb_q(delta_max_q)
    gamma = arb(4) * (arb(1) - arb(1) / lam) / d
    gamma2 = gamma * gamma

    # 1. Small-t regime: t in (0, t0]
    t0 = arb(1) / arb(10)
    small_val = F_small_upper(t0, ks, ws) * arb(4)
    assert small_val < gamma2, f"small-t check failed: {small_val} vs {gamma2}"
    print(f"Small-t (0, 0.1] OK: max_lhs/gamma^2 <= {float((small_val / gamma2).upper()):.6f}", flush=True)

    # 2. Large-t regime: t >= Tmax
    Tmax = arb(100)
    wf_large = arb(1) + (arb(4) * delta_max) / (Tmax * (arb(1) - arb(2) * delta_max))
    large_val = F_large_upper(Tmax, ks, ws) * (wf_large ** 2)
    assert large_val < gamma2, f"large-t check failed: {large_val} vs {gamma2}"
    print(f"Large-t [100, inf) OK: max_lhs/gamma^2 <= {float((large_val / gamma2).upper()):.6f}", flush=True)

    # 3. Middle regime: [0.1, 100] covered by contiguous intervals with adaptive bisection
    grid = []
    for m in range(10, 2000):
        grid.append((Q(m, 100), Q(m + 1, 100)))
    for m in range(200, 1000):
        grid.append((Q(m, 10), Q(m + 1, 10)))

    assert grid[0][0] == Q(1, 10) and grid[-1][1] == Q(100, 1)
    for idx in range(len(grid) - 1):
        assert grid[idx][1] == grid[idx + 1][0]

    total_sub = 0
    max_ratio = 0.0
    peak_t = 0.0
    for idx, (a_q, b_q) in enumerate(grid):
        cnt, r, pt = verify_interval(a_q, b_q, ks, ws, delta_max, gamma2)
        total_sub += cnt
        if r > max_ratio:
            max_ratio = r
            peak_t = pt
        if (idx + 1) % 700 == 0:
            print(f"Verified {idx + 1}/{len(grid)} base intervals ({total_sub} leaves, up to t={float(b_q):.2f}), max ratio={max_ratio:.6f}", flush=True)

    print(f"All {len(grid)} base intervals ({total_sub} verified leaves) OK! Peak lhs/gamma^2 <= {max_ratio:.6f} near t={peak_t:.3f}", flush=True)

    # 4. Final dissipation bound coefficients
    c_lam = (lam * lam) / (arb(4) * (lam - arb(1)))
    A_arb = c_lam * I1 / d
    B_arb = c_lam * I0 * d

    # Clean rational upper bounds for A and B
    A_rat = Q(11448, 1000000)   # 0.011448
    B_rat = Q(5687, 1000)       # 5.687
    assert A_arb < arb_q(A_rat), f"A_arb={A_arb} not < {A_rat}"
    assert B_arb < arb_q(B_rat), f"B_arb={B_arb} not < {B_rat}"

    # Verify for 0 <= theta <= 2 degrees (q = tan(theta) <= tan(pi/90))
    q_tan2 = (arb.pi() / arb(90)).tan()
    q_tan2_rat = Q(34921, 1000000)
    assert q_tan2 < arb_q(q_tan2_rat)
    eps_tan2 = A_arb + B_arb * (q_tan2 ** 2)
    eps_tan2_rat = A_rat + B_rat * (q_tan2_rat ** 2)
    assert eps_tan2 < arb_q(Q(1839, 100000))
    assert eps_tan2_rat < Q(1839, 100000)

    # Also verify at conservative q = 0.035 for direct comparison with previous scripts
    q_035 = Q(35, 1000)
    eps_035 = A_arb + B_arb * (arb_q(q_035) ** 2)
    eps_035_rat = A_rat + B_rat * (q_035 ** 2)
    assert eps_035 < arb_q(Q(1842, 100000))
    assert eps_035_rat < Q(1842, 100000)

    # Compare against previous cubic bound (0.02209) and original quadratic bound (0.02244)
    old_cubic_035 = Q(259081, 15244000) + Q(9585997, 2307200) * (q_035 ** 2)
    old_quad_035 = Q(69169, 4058700) + Q(5741027, 1304000) * (q_035 ** 2)
    assert A_rat < Q(259081, 15244000)
    assert B_rat > Q(9585997, 2307200)
    assert eps_035_rat < old_cubic_035

    print("=== VERIFICATION PASSED ===")
    print(f"I1 = {float(I1):.10f}, I0 = {float(I0):.10f}")
    print(f"gamma = {float(gamma):.10f}, sqrt(max_ratio) = {max_ratio**0.5:.6f}")
    print(f"A_arb = {float(A_arb):.10f} < A_rat = {A_rat} ({float(A_rat):.6f})")
    print(f"B_arb = {float(B_arb):.10f} < B_rat = {B_rat} ({float(B_rat):.6f})")
    print(f"eps(tan 2 deg) = {float(eps_tan2):.10f} < {float(eps_tan2_rat):.10f} < 0.01839")
    print(f"eps(q = 0.035) = {float(eps_035):.10f} < {float(eps_035_rat):.10f} < 0.01842")
    print("q^2 coefficient exceeds the cubic certificate; the new formula is not smaller for every q")
    print(f"Previous cubic (q=0.035): {float(old_cubic_035):.10f}")
    print(f"Previous quad  (q=0.035): {float(old_quad_035):.10f}")
    print(f"Relative reduction vs cubic (at q=0.035): {float(1 - eps_035_rat / old_cubic_035)*100:.2f}%")
    print(f"Relative reduction vs cubic (at tan 2°):  {float(1 - eps_tan2_rat / old_cubic_035)*100:.2f}%")
    print(f"Relative reduction vs quad  (at q=0.035): {float(1 - eps_035_rat / old_quad_035)*100:.2f}%")
    print(f"Elapsed: {time.time() - start:.2f} s")

if __name__ == "__main__":
    main()
