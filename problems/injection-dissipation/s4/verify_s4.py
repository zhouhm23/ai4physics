"""
Rigorous Arb-interval verification for Problem 4 (plane shear flow with uniform injection/suction):
  epsilon <= A_rat + B_rat * q^2  for all R >= 10000.
Method:
  1. Truncated profile p(s) = (1/Z)*((1 + a*s)*exp(-k1*s) + w*exp(-k2*s)) on [0, 1],
     with k1 = 50, k2 = 9/2, a = 47, w = 9/400, d = 646, lam = 43/20.
  2. Exponentially decaying 2-wall merging factor W(x) from exact biharmonic/harmonic
     energy minimization on [delta, 1 - delta], valid uniformly for R >= 10000.
  3. Schatten-4 norm bound on the single-wall block operator M_alpha:
       ||M_alpha||_op^4 <= (1/2) tr(M_alpha^4)
     Combined with anti-unitary pairing of S_w (tr(S_w^4) <= (1/2) ||S_w||_HS^4)
     and Cauchy-Schwarz on tr(S_w^2 T_b^T T_b), checking:
       (a) G(t) * W(x)^4 < gamma^4   (where G(t) = tr((T_b(p_tilde)^T T_b(p_tilde))^2)),
       (b) 2*sqrt(2) * H(t) * W(x)^2 < gamma^2   (where H(t) = ||S_w(p_tilde)||_HS^2),
     implies 2*||M_alpha||_op * W(x) < gamma uniformly for ALL alpha in [0, 2*pi).
  4. On small-t (0, t_min] and large-t [t_max, inf), the simpler HS bound F(t)*W(x)^2 < gamma^2
     (which also holds uniformly for all alpha via Lemma 2) is verified analytically.
"""
import math
import time
from fractions import Fraction as Q
from flint import arb, ctx

if not __debug__:
    raise RuntimeError("run without -O")

ctx.prec = 128

def arb_q(q: Q) -> arb:
    return arb(q.numerator) / arb(q.denominator)

# Degree-2 Taylor jet (a + b*h + c*h^2) over Arb for tight enclosure of rational functions
class Jet2:
    __slots__ = ('a', 'b', 'c')
    def __init__(self, a, b=None, c=None):
        self.a = a
        self.b = arb(0) if b is None else b
        self.c = arb(0) if c is None else c
    def __add__(self, o):
        if isinstance(o, Jet2):
            return Jet2(self.a + o.a, self.b + o.b, self.c + o.c)
        return Jet2(self.a + o, self.b, self.c)
    def __radd__(self, o):
        return Jet2(o + self.a, self.b, self.c)
    def __sub__(self, o):
        if isinstance(o, Jet2):
            return Jet2(self.a - o.a, self.b - o.b, self.c - o.c)
        return Jet2(self.a - o, self.b, self.c)
    def __rsub__(self, o):
        return Jet2(o - self.a, -self.b, -self.c)
    def __neg__(self):
        return Jet2(-self.a, -self.b, -self.c)
    def __mul__(self, o):
        if isinstance(o, Jet2):
            return Jet2(self.a*o.a, self.a*o.b + self.b*o.a, self.a*o.c + self.b*o.b + self.c*o.a)
        return Jet2(self.a*o, self.b*o, self.c*o)
    def __rmul__(self, o):
        return Jet2(o*self.a, o*self.b, o*self.c)
    def __truediv__(self, o):
        if isinstance(o, Jet2):
            inv_a = arb(1) / o.a
            q0 = self.a * inv_a
            q1 = (self.b - q0 * o.b) * inv_a
            q2 = (self.c - q0 * o.c - q1 * o.b) * inv_a
            return Jet2(q0, q1, q2)
        inv_o = arb(1) / o
        return Jet2(self.a*inv_o, self.b*inv_o, self.c*inv_o)
    def __rtruediv__(self, o):
        inv_a = arb(1) / self.a
        q0 = o * inv_a
        q1 = (-q0 * self.b) * inv_a
        q2 = (-q0 * self.c - q1 * self.b) * inv_a
        return Jet2(q0, q1, q2)
    def __pow__(self, n):
        assert isinstance(n, int) and n >= 1
        r = self
        for _ in range(n - 1):
            r = r * self
        return r

def add_rate(r1, r2):
    return (r1[0]+r2[0], r1[1]+r2[1], r1[2]+r2[2])

def eval_rate(r, k1, k2, t):
    return arb(r[0])*k1 + arb(r[1])*k2 + arb(r[2])*t

def add_term(d, key, val):
    if key in d:
        d[key] = d[key] + val
    else:
        d[key] = val

def poly_exp_antideriv_neg(p, r_val):
    res = []
    pf = math.factorial(p)
    r_pow = r_val
    for j in range(p + 1):
        res.append((p - j, arb(pf // math.factorial(p - j)) / r_pow))
        r_pow = r_pow * r_val
    return res

def compute_G_generic(t, k1, k2, c0, c1, c2):
    """Exact algebraic G(t) = tr((T_b(p_tilde)^T T_b(p_tilde))^2) on [0, inf).
    Works for t as arb or Jet2."""
    two = arb(2)
    b1 = k1 + two * t
    b2 = k2 + two * t
    R_k1t = (1, 0, 1); R_k2t = (0, 1, 1); R_mt = (0, 0, -1); R_m2t = (0, 0, -2)

    g_terms = [
        (0, R_k1t, (c0 * t) / (b1*b1) + (c1 * two * t) / (b1*b1*b1)),
        (1, R_k1t, (c1 * t) / (b1*b1)),
        (0, R_k2t, (c2 * t) / (b2*b2)),
    ]
    h_raw = [
        (1, 0, R_k1t,  (c0 * t) / b1),
        (0, 1, R_k1t, -(c0 * t) / b1),
        (0, 0, R_k1t,  (c0 * t) / (b1*b1)),
        (2, 0, R_k1t,  (c1 * t) / b1),
        (1, 1, R_k1t, -(c1 * t) / b1),
        (1, 0, R_k1t,  (c1 * two * t) / (b1*b1)),
        (0, 1, R_k1t, -(c1 * t) / (b1*b1)),
        (0, 0, R_k1t,  (c1 * two * t) / (b1*b1*b1)),
        (1, 0, R_k2t,  (c2 * t) / b2),
        (0, 1, R_k2t, -(c2 * t) / b2),
        (0, 0, R_k2t,  (c2 * t) / (b2*b2)),
    ]
    h_map = {}
    for pu, pv, ru, cf in h_raw:
        add_term(h_map, (pu, pv, ru), cf)
    h_terms = [(pu, pv, ru, cf) for (pu, pv, ru), cf in h_map.items()]

    K = {}
    for q1, r1, cf1 in g_terms:
        for q2, r2, cf2 in g_terms:
            prod = (cf1 * cf2) / (two * t)
            add_term(K, (q1, q2, add_rate(r1, R_m2t), r2), prod)
            add_term(K, (q1, q2, r1, r2), -prod)

    for q2, r2, cf2 in g_terms:
        for pu, pv1, ru, cfh in h_terms:
            r_u = add_rate(ru, R_mt)
            r_u_val = eval_rate(r_u, k1, k2, t)
            anti = poly_exp_antideriv_neg(pu, r_u_val)
            base_cf = cf2 * cfh
            for pw, acf in anti:
                add_term(K, (pv1 + pw, q2, add_rate(r_u, R_mt), r2), base_cf * acf)
                add_term(K, (pv1, q2 + pw, R_mt, add_rate(r2, r_u)), -(base_cf * acf))

    for pu1, pv1, ru1, cf1 in h_terms:
        for pu2, pv2, ru2, cf2 in h_terms:
            r_u = add_rate(ru1, ru2)
            r_u_val = eval_rate(r_u, k1, k2, t)
            anti = poly_exp_antideriv_neg(pu1 + pu2, r_u_val)
            base_cf = cf1 * cf2
            for pw, acf in anti:
                add_term(K, (pv1, pv2 + pw, R_mt, add_rate(r_u, R_mt)), base_cf * acf)

    K_items = list(K.items())
    rate_cache = {}
    def get_rate(r):
        if r not in rate_cache:
            rate_cache[r] = eval_rate(r, k1, k2, t)
        return rate_cache[r]

    total = Jet2(arb(0)) if isinstance(t, Jet2) else arb(0)
    for idx1, ((p1, q1, a1, b1), c_1) in enumerate(K_items):
        for idx2 in range(idx1, len(K_items)):
            (p2, q2, a2, b2), c_2 = K_items[idx2]
            mult = arb(1) if idx1 == idx2 else two
            p = p1 + p2; q = q1 + q2
            ra = add_rate(a1, a2)
            rb = add_rate(b1, b2)
            # Combine ra + rb symbolically BEFORE evaluating to prevent T - T wrapping!
            b_val = get_rate(rb)
            ab_val = get_rate(add_rate(ra, rb))
            s_int = Jet2(arb(0)) if isinstance(t, Jet2) else arb(0)
            for r in range(q + 1):
                num = arb(math.comb(q, r) * math.factorial(p + r) * math.factorial(q - r))
                s_int = s_int + num / ((ab_val ** (p + r + 1)) * (b_val ** (q - r + 1)))
            total = total + (mult * c_1 * c_2) * s_int
    return two * total

def compute_H_generic(t, k1, k2, c0, c1, c2):
    """Exact algebraic H(t) = ||S_w(p_tilde)||_HS^2 on [0, inf).
    Uses J0*J2 - J1^2 = (1 - (2 + 4t^2 s^2)e^{-2ts} + e^{-4ts}) / (16 t^2)."""
    terms = [(c0, 0, k1), (c1, 1, k1), (c2, 0, k2)]
    two = arb(2); four = arb(4); sixteen = arb(16)
    total = Jet2(arb(0)) if isinstance(t, Jet2) else arb(0)
    for ci, mi, ki in terms:
        for cj, mj, kj in terms:
            A = ki + kj
            B = kj
            for r in range(mj + 1):
                comb = arb(math.comb(mj, r))
                n = mi + mj - r
                d_int = arb(math.factorial(r)) / ((B + two * t) ** (r + 1))
                fn = arb(math.factorial(n))
                fn2 = arb(math.factorial(n + 2))
                s_H = (fn / (A ** (n + 1))
                       - two * fn / ((A + two * t) ** (n + 1))
                       - four * (t * t) * fn2 / ((A + two * t) ** (n + 3))
                       + fn / ((A + four * t) ** (n + 1))) / (sixteen * t * t)
                total = total + (ci * cj * comb) * d_int * s_H
    return total

def enclose_jet2(fn, a_arb, b_arb, *args):
    """Rigorous Arb enclosure of fn(t) for t in [a_arb, b_arb] using degree-2 Taylor expansion:
       fn(t) in fn(mid) + fn'(mid)*[-rad, rad] + (1/2)*fn''(T)*[0, rad^2]."""
    mid = (a_arb + b_arb) / arb(2)
    rad = (b_arb - a_arb) / arb(2)
    T = arb(mid, rad)
    # Verify containment
    assert T.lower() <= a_arb and T.upper() >= b_arb
    dx = arb(0, rad)
    dx2 = arb(rad * rad / arb(2), rad * rad / arb(2))
    j_pt = fn(Jet2(mid, arb(1), arb(0)), *args)
    j_int = fn(Jet2(T, arb(1), arb(0)), *args)
    return j_pt.a + j_pt.b * dx + j_int.c * dx2

def W_arb_upper(x_lower: arb) -> arb:
    """Monotone non-increasing upper bound W(x) >= max(C_b(x), C_w(x)) for all x >= x_lower."""
    if not (x_lower >= arb(4)):
        return arb(2)
    e = (-x_lower).exp()
    e2 = e * e
    x = x_lower
    eta_E = ((arb(4)*e2)**2 + arb(2)*(arb(4)*x*e2)**2 + (arb(4)*x*e + arb(4)*x*x*e2)**2).sqrt()
    eta_Q = ((arb(16)*e2)**2 + arb(2)*(arb(8)*e + arb(16)*x*e2)**2 + (arb(8)*x*e + arb(16)*x*x*e2)**2).sqrt()
    assert eta_E < arb(2)
    w_val = arb(1) + eta_Q / (arb(2) - eta_E)
    return arb(2) if not (w_val < arb(2)) else w_val

def int_sm_exp_arb(m, k):
    e = (-k).exp()
    if m == 0:
        return (arb(1) - e) / k
    elif m == 1:
        return (arb(1) - (arb(1) + k) * e) / (k * k)
    elif m == 2:
        return (arb(2) - (arb(2) + arb(2)*k + k*k) * e) / (k ** 3)
    raise ValueError(m)

def main():
    t_start = time.time()

    # Exact rational parameters
    k1_q = Q(50, 1)
    k2_q = Q(9, 2)
    a_q  = Q(47, 1)
    w_q  = Q(9, 400)
    d_q  = Q(646, 1)
    lam_q = Q(43, 20)
    R_min_q = Q(10000, 1)

    k1 = arb_q(k1_q)
    k2 = arb_q(k2_q)
    a_p = arb_q(a_q)
    w_p = arb_q(w_q)
    d = arb_q(d_q)
    lam = arb_q(lam_q)
    dmax = arb_q(d_q / R_min_q)
    assert dmax < arb_q(Q(1, 2))
    L_over_dmax = (arb(1) - arb(2) * dmax) / dmax

    # Normalization Z = int_0^1 ((1 + a*s)*e^{-k1 s} + w*e^{-k2 s}) ds
    Z = int_sm_exp_arb(0, k1) + a_p * int_sm_exp_arb(1, k1) + w_p * int_sm_exp_arb(0, k2)
    c0 = arb(1) / Z
    c1 = a_p / Z
    c2 = w_p / Z
    assert c0 > arb(0) and c1 > arb(0) and c2 > arb(0)

    # Exact profile integrals I1, I0
    I1 = (arb(1) / arb(2)) * (
        c0*c0 * int_sm_exp_arb(0, arb(2)*k1)
        + arb(2)*c0*c1 * int_sm_exp_arb(1, arb(2)*k1)
        + c1*c1 * int_sm_exp_arb(2, arb(2)*k1)
        + arb(2)*c0*c2 * int_sm_exp_arb(0, k1 + k2)
        + arb(2)*c1*c2 * int_sm_exp_arb(1, k1 + k2)
        + c2*c2 * int_sm_exp_arb(0, arb(2)*k2)
    )
    h0 = c0 / k1 + c1 / (k1 * k1)
    h1 = c1 / k1
    h2 = c2 / k2
    C0 = (h0 + h1) * (-k1).exp() + h2 * (-k2).exp()
    term_sq = (
        h0*h0 * int_sm_exp_arb(0, arb(2)*k1)
        + arb(2)*h0*h1 * int_sm_exp_arb(1, arb(2)*k1)
        + h1*h1 * int_sm_exp_arb(2, arb(2)*k1)
        + arb(2)*h0*h2 * int_sm_exp_arb(0, k1 + k2)
        + arb(2)*h1*h2 * int_sm_exp_arb(1, k1 + k2)
        + h2*h2 * int_sm_exp_arb(0, arb(2)*k2)
    )
    term_lin = h0 * int_sm_exp_arb(0, k1) + h1 * int_sm_exp_arb(1, k1) + h2 * int_sm_exp_arb(0, k2)
    I0 = (arb(1) / arb(2)) * (term_sq - arb(2)*C0*term_lin + C0*C0)

    gamma = arb(4) * (arb(1) - arb(1) / lam) / d
    gamma2 = gamma * gamma
    gamma4 = gamma2 * gamma2
    sqrt2_2 = arb(2) * arb(2).sqrt()

    terms_p = [(c0, 0, k1), (c1, 1, k1), (c2, 0, k2)]

    # ------------------------------------------------------------------
    # Region 1: Small-t tail t in (0, t_min], t_min = 1/4 = 0.25
    # Using J0 <= s1, J1 <= t*s1^2/2, J2 <= t^2*s1^3/3, e^{-2t Delta} <= 1, W <= 2:
    # F(t) <= 2 t^2 * sum_{i,j,r} c_i c_j C(m_j, r) [ (n+4)!/(A^{n+5}) * r!/(B^{r+1}) / 3
    #                                               + (n+3)!/(A^{n+4}) * (r+1)!/(B^{r+2}) / 2 ]
    # ------------------------------------------------------------------
    t_min_q = Q(1, 4)
    t_min = arb_q(t_min_q)
    C_small = arb(0)
    for ci, mi, ki in terms_p:
        for cj, mj, kj in terms_p:
            A = ki + kj; B = kj
            for r in range(mj + 1):
                comb = arb(math.comb(mj, r))
                n = mi + mj - r
                t_a = (arb(math.factorial(n + 4)) / (A ** (n + 5))) * (arb(math.factorial(r)) / (B ** (r + 1))) / arb(3)
                t_b = (arb(math.factorial(n + 3)) / (A ** (n + 4))) * (arb(math.factorial(r + 1)) / (B ** (r + 2))) / arb(2)
                C_small = C_small + arb(2) * ci * cj * comb * (t_a + t_b)
    small_lhs = C_small * (t_min ** 2) * arb(4)  # W^2 <= 4
    assert small_lhs < gamma2, f"Small-t failed: {float(small_lhs/gamma2)}"
    print(f"[Region 1] t in (0, {t_min_q}]: F(t)*W^2/gamma^2 <= {float((small_lhs/gamma2).upper()):.6f} < 1  OK", flush=True)

    # ------------------------------------------------------------------
    # Region 2: Large-t tail t in [t_max, inf), t_max = 80
    # Using J0 <= 1/(2t), J1 <= 1/(4t), J2 <= 1/(4t):
    # F(t) <= sum_{i,j,r} 2 c_i c_j C(m_j, r) * (n! / A^{n+1}) *
    #         [ (1/(8 t^2)) * r!/(B + 2t)^{r+1} + (1/(8 t)) * (r+1)!/(B + 2t)^{r+2} ]
    # Every term is strictly decreasing in t, so evaluate at t = t_max!
    # ------------------------------------------------------------------
    t_max_q = Q(80, 1)
    t_max = arb_q(t_max_q)
    F_large = arb(0)
    for ci, mi, ki in terms_p:
        for cj, mj, kj in terms_p:
            A = ki + kj; B = kj
            for r in range(mj + 1):
                comb = arb(math.comb(mj, r))
                n = mi + mj - r
                s_part = arb(math.factorial(n)) / (A ** (n + 1))
                d_part = (arb(math.factorial(r)) / (arb(8) * t_max * t_max * ((B + arb(2)*t_max) ** (r + 1)))
                          + arb(math.factorial(r + 1)) / (arb(8) * t_max * ((B + arb(2)*t_max) ** (r + 2))))
                F_large = F_large + arb(2) * ci * cj * comb * s_part * d_part
    W_large = W_arb_upper(t_max * L_over_dmax)
    large_lhs = F_large * (W_large ** 2)
    assert large_lhs < gamma2, f"Large-t failed: {float(large_lhs/gamma2)}"
    print(f"[Region 2] t in [{t_max_q}, inf): F(t)*W^2/gamma^2 <= {float((large_lhs/gamma2).upper()):.6f} < 1  OK", flush=True)

    # ------------------------------------------------------------------
    # Region 3: Compact middle interval t in [t_min, t_max] = [1/4, 80]
    # Verify BOTH G(T)*W(a)^4 < gamma^4 AND 2*sqrt(2)*H(T)*W(a)^2 < gamma^2
    # with adaptive bisection on exact rational endpoints.
    # ------------------------------------------------------------------
    # Build initial coarse rational partition
    grid = [t_min_q]
    def add_seg(start_q, end_q, n_steps):
        step = (end_q - start_q) / n_steps
        for i in range(1, n_steps + 1):
            grid.append(start_q + step * i)

    add_seg(Q(1, 4), Q(1, 1), 15)
    add_seg(Q(1, 1), Q(5, 1), 20)
    add_seg(Q(5, 1), Q(25, 1), 100)
    add_seg(Q(25, 1), Q(80, 1), 55)
    assert grid[0] == t_min_q and grid[-1] == t_max_q

    stack = [(grid[i], grid[i+1], 0) for i in range(len(grid) - 1)][::-1]
    n_verified = 0
    max_G_ratio = 0.0
    max_G_t = 0.0
    max_H_ratio = 0.0
    max_depth = 0

    while stack:
        a_i, b_i, depth = stack.pop()
        a_arb = arb_q(a_i)
        b_arb = arb_q(b_i)
        W_up = W_arb_upper(a_arb * L_over_dmax)
        G_enc = enclose_jet2(compute_G_generic, a_arb, b_arb, k1, k2, c0, c1, c2)
        H_enc = enclose_jet2(compute_H_generic, a_arb, b_arb, k1, k2, c0, c1, c2)
        lhs_G = G_enc * (W_up ** 4)
        lhs_H = sqrt2_2 * H_enc * (W_up ** 2)

        ok_G = bool(lhs_G < gamma4)
        ok_H = bool(lhs_H < gamma2)
        if ok_G and ok_H:
            n_verified += 1
            rG = float((lhs_G / gamma4).upper())
            rH = float((lhs_H / gamma2).upper())
            if rG > max_G_ratio:
                max_G_ratio = rG
                max_G_t = float((a_i + b_i) / 2)
            if rH > max_H_ratio:
                max_H_ratio = rH
            if depth > max_depth:
                max_depth = depth
            if n_verified % 50 == 0:
                print(f'  ... verified {n_verified} intervals (up to t={float(b_i):.3f}, max_G_ratio={max_G_ratio:.6f})', flush=True)
        else:
            assert depth < 14, f"Bisection depth exceeded at [{float(a_i)}, {float(b_i)}]: rG={float((lhs_G/gamma4).upper())}, rH={float((lhs_H/gamma2).upper())}"
            m_i = (a_i + b_i) / 2
            stack.append((m_i, b_i, depth + 1))
            stack.append((a_i, m_i, depth + 1))

    print(f"[Region 3] t in [{t_min_q}, {t_max_q}]: verified {n_verified} intervals (max depth {max_depth})  OK", flush=True)
    print(f"  max G(t)*W^4/gamma^4 = {max_G_ratio:.6f} (root4 = {max_G_ratio**0.25:.6f}) near t={max_G_t:.3f}", flush=True)
    print(f"  max 2*sqrt(2)*H(t)*W^2/gamma^2 = {max_H_ratio:.6f} < 1", flush=True)

    # ------------------------------------------------------------------
    # Final coefficients A, B and epsilon bounds
    # ------------------------------------------------------------------
    pref = (lam * lam) / (arb(4) * (lam - arb(1)))
    A_arb = pref * I1 / d
    B_arb = pref * I0 * d

    A_rat = Q(10329, 1000000) # 0.010329
    B_rat = Q(1253, 200)      # 6.265
    assert A_arb < arb_q(A_rat), f"A_arb={float(A_arb.upper())} >= {float(A_rat)}"
    assert B_arb < arb_q(B_rat), f"B_arb={float(B_arb.upper())} >= {float(B_rat)}"

    q_tan2 = (arb.pi() / arb(90)).tan()
    q_tan2_rat = Q(34921, 1000000)
    assert q_tan2 < arb_q(q_tan2_rat)
    eps_tan2 = A_arb + B_arb * (q_tan2 ** 2)
    eps_tan2_rat = A_rat + B_rat * (q_tan2_rat ** 2)
    assert eps_tan2 < arb_q(Q(1797, 100000))
    assert eps_tan2_rat < Q(1797, 100000)

    q_035 = Q(35, 1000)
    eps_035 = A_arb + B_arb * (arb_q(q_035) ** 2)
    eps_035_rat = A_rat + B_rat * (q_035 ** 2)
    assert eps_035 < arb_q(Q(1801, 100000))
    assert eps_035_rat < Q(1801, 100000)

    # Compare with the previous Hilbert-Schmidt bound 1431/125000 + 5.687 q^2.
    prev_A = Q(1431, 125000)
    prev_B = Q(5687, 1000)
    prev_tan2 = prev_A + prev_B * (q_tan2_rat ** 2)
    assert A_rat < prev_A
    assert B_rat > prev_B
    assert eps_tan2_rat < prev_tan2

    # Crossover q where new rational bound beats previous rational bound:
    # A_rat + B_rat q^2 < prev_A + prev_B q^2  <=>  q^2 < (prev_A - A_rat) / (B_rat - prev_B)
    q2_cross = (prev_A - A_rat) / (B_rat - prev_B)
    q_cross = float(q2_cross) ** 0.5
    deg_cross = math.degrees(math.atan(q_cross))

    print("\n=== VERIFICATION PASSED ===", flush=True)
    print(f"I1 = {float(I1):.10f}, I0 = {float(I0):.10f}, Z = {float(Z):.10f}")
    print(f"gamma = {float(gamma):.10f}")
    print(f"A_arb = {float(A_arb.upper()):.10f} < A_rat = {A_rat} ({float(A_rat):.6f})")
    print(f"B_arb = {float(B_arb.upper()):.10f} < B_rat = {B_rat} ({float(B_rat):.6f})")
    print(f"eps(tan 2 deg) = {float(eps_tan2.upper()):.10f} < {float(eps_tan2_rat):.10f} < 0.01797")
    print(f"eps(q = 0.035) = {float(eps_035.upper()):.10f} < {float(eps_035_rat):.10f} < 0.01801")
    print(f"Previous HS bound (at tan 2 deg): {float(prev_tan2):.10f} (< 0.01839)")
    print(f"Relative reduction vs 0.01839 (exact Arb): {float(1 - eps_tan2.upper()/arb_q(prev_tan2))*100:.2f}%")
    print(f"Relative reduction vs 0.01839 (rational):  {float(1 - eps_tan2_rat/prev_tan2)*100:.2f}%")
    print(f"Beats previous 2-exp HS bound for q < {q_cross:.5f} (theta < {deg_cross:.2f} deg)")
    print(f"Elapsed: {time.time() - t_start:.2f} s")

if __name__ == "__main__":
    main()
