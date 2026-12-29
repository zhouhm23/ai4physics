"""
Exact (discontinuity-free) quadrature verification of G(t), H(t), F(t) and Item 4.
"""
import math
import numpy as np
from scipy import integrate
from numpy.polynomial.legendre import leggauss
from fractions import Fraction as Q
from flint import arb, ctx
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import verify_s4

ctx.prec = 128

k1_f, k2_f, a_f, w_f = 50.0, 4.5, 47.0, 9.0/400.0
Z_quad, _ = integrate.quad(lambda s: (1 + a_f*s)*math.exp(-k1_f*s) + w_f*math.exp(-k2_f*s), 0.0, 1.0, epsabs=1e-14, epsrel=1e-14)
c0_f, c1_f, c2_f = 1.0/Z_quad, a_f/Z_quad, w_f/Z_quad

def p_tilde(s):
    return (c0_f + c1_f*s)*np.exp(-k1_f*s) + c2_f*np.exp(-k2_f*s)

# Exact kernel T_b(u, v) = int_{max(u,v)}^inf exp(-t*(s-u)) * p_tilde(s) * t*(s-v)*exp(-t*(s-v)) ds
# Using exact 1D integral for int_m^inf s^p exp(-r*s) ds (or scipy.integrate.quad)
def Tb_kernel_quad(u, v, t):
    m = max(u, v)
    # Transform s = m + x, x in [0, inf)
    # integrand = p_tilde(m+x) * t*(m+x-v) * exp(-t*(2*m+2*x-u-v))
    val, _ = integrate.quad(
        lambda x: p_tilde(m + x) * t * (m + x - v) * math.exp(-t * (2*m + 2*x - u - v)),
        0.0, np.inf, epsabs=1e-15, epsrel=1e-13
    )
    return val

# Verify the semi-separable formula for T_b(u, v) in verify_s4.py!
def Tb_kernel_formula(u, v, t):
    b1 = k1_f + 2*t
    b2 = k2_f + 2*t
    if u <= v:
        g = ((c0_f*t/b1**2 + 2*c1_f*t/b1**3 + c1_f*t*v/b1**2)*math.exp(-(k1_f+t)*v)
             + (c2_f*t/b2**2)*math.exp(-(k2_f+t)*v))
        return math.exp(t*u) * g
    else:
        h = ((((c0_f*t/b1)*(u - v) + c0_f*t/b1**2
               + (c1_f*t/b1)*(u*u - u*v) + (c1_f*t/b1**2)*(2*u - v) + 2*c1_f*t/b1**3) * math.exp(-(k1_f+t)*u))
             + (((c2_f*t/b2)*(u - v) + c2_f*t/b2**2) * math.exp(-(k2_f+t)*u)))
        return math.exp(t*v) * h

print("Checking T_b(u, v) semi-separable formula vs direct quad:")
max_tb_err = 0.0
for t in [0.25, 1.0, 10.9, 80.0]:
    for u in [0.0, 0.03, 0.2, 0.8]:
        for v in [0.0, 0.05, 0.2, 1.1]:
            q_val = Tb_kernel_quad(u, v, t)
            f_val = Tb_kernel_formula(u, v, t)
            rel = abs(q_val - f_val) / max(abs(q_val), 1e-30)
            max_tb_err = max(max_tb_err, rel)
print(f"Max relative error of T_b(u,v) formula = {max_tb_err:.3e}")

# Now compute G(t) = 2 * int_{0 <= v1 <= v2 < inf} K(v1, v2)^2 dv1 dv2
# where K(v1, v2) = int_0^inf T_b(u, v1) T_b(u, v2) du
# Use composite Gauss-Legendre on [0, L] splitting u at v1, v2 and splitting v1 <= v2!
def G_exact_quad(t):
    # First compute K(v1, v2) using exact split in u: [0, v1], [v1, v2], [v2, inf)
    def K_val(v1, v2):
        # v1 <= v2
        i1, _ = integrate.quad(lambda u: Tb_kernel_formula(u, v1, t)*Tb_kernel_formula(u, v2, t), 0.0, v1, epsabs=1e-16, epsrel=1e-12)
        i2, _ = integrate.quad(lambda u: Tb_kernel_formula(u, v1, t)*Tb_kernel_formula(u, v2, t), v1, v2, epsabs=1e-16, epsrel=1e-12)
        i3, _ = integrate.quad(lambda u: Tb_kernel_formula(u, v1, t)*Tb_kernel_formula(u, v2, t), v2, np.inf, epsabs=1e-16, epsrel=1e-12)
        return i1 + i2 + i3

    # Integrate 2 * K(v1, v2)^2 over 0 <= v1 <= v2 < inf using graded panels on v1, v2
    # v2 = v1 + dv, dv >= 0
    # Use 2D Gauss-Legendre on mapped (v1, dv) with exponential/algebraic map
    edges = [0.0, 0.02, 0.06, 0.15, 0.4, 1.0, 2.5, 6.0]
    xi, wi = leggauss(10)
    pts, wts = [], []
    for i in range(len(edges)-1):
        a, b = edges[i], edges[i+1]
        pts.append(0.5*(b-a)*xi + 0.5*(a+b))
        wts.append(0.5*(b-a)*wi)
    v_pts = np.concatenate(pts)
    v_wts = np.concatenate(wts)
    total = 0.0
    for i in range(len(v_pts)):
        v1 = v_pts[i]
        w1 = v_wts[i]
        for j in range(len(v_pts)):
            dv = v_pts[j]
            w2 = v_wts[j]
            kv = K_val(v1, v1 + dv)
            total += w1 * w2 * kv * kv
    return 2.0 * total

# Also check H(t) = ||S_w(p_tilde)||_HS^2 using the exact formula from J0*J2 - J1^2:
# H(t) = int_0^inf ds1 int_0^inf dDelta p_tilde(s1) p_tilde(s1 + Delta) e^{-2t Delta} * (J0(s1)J2(s1) - J1(s1)^2)
# First verify J0(s1)J2(s1) - J1(s1)^2 against direct definition of J_m(s1)!
# Wait: what is J_m(s1) in p4b?
# J_m(s1) = int_0^{s1} (t*(s1 - v))^m * exp(-2*t*(s1 - v)) dv = (1/t) int_0^{t*s1} x^m exp(-2x) dx!
def Jm(m, s1, t):
    val, _ = integrate.quad(lambda v: ((t*(s1 - v))**m) * math.exp(-2*t*(s1 - v)), 0.0, s1, epsabs=1e-15, epsrel=1e-13)
    return val

print("\nChecking J0*J2 - J1^2 identity:")
max_J_err = 0.0
for t in [0.25, 1.0, 10.9, 80.0]:
    for s1 in [0.01, 0.1, 0.5, 2.0]:
        j0, j1, j2 = Jm(0, s1, t), Jm(1, s1, t), Jm(2, s1, t)
        lhs = j0*j2 - j1*j1
        rhs = (1.0 - (2.0 + 4.0*t*t*s1*s1)*math.exp(-2*t*s1) + math.exp(-4*t*s1)) / (16.0*t*t)
        max_J_err = max(max_J_err, abs(lhs - rhs) / max(abs(lhs), 1e-30))
print(f"Max relative error of J0*J2 - J1^2 identity = {max_J_err:.3e}")

# Verify H(t) by direct 2D integral over s1 >= 0, Delta >= 0 (and compare with verify_s4.compute_H_generic)
def H_exact_quad(t):
    # Inner integral over Delta in [0, inf): int_0^inf p_tilde(s1+Delta) exp(-2t*Delta) dDelta
    def inner(s1):
        val, _ = integrate.quad(lambda D: p_tilde(s1 + D)*math.exp(-2*t*D), 0.0, np.inf, epsabs=1e-16, epsrel=1e-13)
        return val
    def outer_integrand(s1):
        j_comb = (1.0 - (2.0 + 4.0*t*t*s1*s1)*math.exp(-2*t*s1) + math.exp(-4*t*s1)) / (16.0*t*t)
        return p_tilde(s1) * inner(s1) * j_comb
    val, _ = integrate.quad(outer_integrand, 0.0, np.inf, epsabs=1e-16, epsrel=1e-12)
    return val

# Also verify H(t) directly from 4D integral of |S_w(v1, v2)|^2? Wait: we know from p4b:
# S_w(v1, v2) = (i/2) * (T_w(v1, v2) - T_w(v2, v1)), where T_w = K_w'^* P K_w
# Let's check ||S_w||_HS^2 DIRECTLY from S_w(v1, v2) = (i/2)*(T_w(v1,v2) - T_w(v2,v1)) on [0, L]
# using split integration (no diagonal discontinuity!)
def Tw_kernel_quad(v1, v2, t):
    m = max(v1, v2)
    val, _ = integrate.quad(
        lambda x: p_tilde(m+x) * (1.0 - t*(m+x-v1)) * t*(m+x-v2) * math.exp(-t*(2*m+2*x-v1-v2)),
        0.0, np.inf, epsabs=1e-15, epsrel=1e-12
    )
    return val

def H_direct_Sw_quad(t):
    # ||S_w||_HS^2 = 2 * int_{0 <= v1 <= v2} |S_w(v1, v2)|^2 dv1 dv2
    # = 2 * int_{0 <= v1 <= v2} (1/4) (T_w(v1, v2) - T_w(v2, v1))^2 dv1 dv2
    edges = [0.0, 0.02, 0.06, 0.15, 0.4, 1.0, 2.5, 6.0]
    xi, wi = leggauss(8)
    pts, wts = [], []
    for i in range(len(edges)-1):
        a, b = edges[i], edges[i+1]
        pts.append(0.5*(b-a)*xi + 0.5*(a+b))
        wts.append(0.5*(b-a)*wi)
    v_pts = np.concatenate(pts)
    v_wts = np.concatenate(wts)
    total = 0.0
    for i in range(len(v_pts)):
        v1 = v_pts[i]; w1 = v_wts[i]
        for j in range(len(v_pts)):
            dv = v_pts[j]; w2 = v_wts[j]
            v2 = v1 + dv
            d = Tw_kernel_quad(v1, v2, t) - Tw_kernel_quad(v2, v1, t)
            total += w1 * w2 * 0.25 * d * d
    return 2.0 * total

k1_a = verify_s4.arb_q(Q(50, 1))
k2_a = verify_s4.arb_q(Q(9, 2))
a_a = verify_s4.arb_q(Q(47, 1))
w_a = verify_s4.arb_q(Q(9, 400))
Z_a = verify_s4.int_sm_exp_arb(0, k1_a) + a_a * verify_s4.int_sm_exp_arb(1, k1_a) + w_a * verify_s4.int_sm_exp_arb(0, k2_a)
c0_a, c1_a, c2_a = arb(1)/Z_a, a_a/Z_a, w_a/Z_a

print("\nChecking G(t) and H(t) code vs exact discontinuity-free quadrature:")
for t_val in [0.25, 1.0, 10.9, 80.0]:
    G_c = float(verify_s4.compute_G_generic(arb(t_val), k1_a, k2_a, c0_a, c1_a, c2_a).mid())
    H_c = float(verify_s4.compute_H_generic(arb(t_val), k1_a, k2_a, c0_a, c1_a, c2_a).mid())
    H_q = H_exact_quad(t_val)
    print(f"t={t_val:5.2f}: H_code={H_c:.10e}, H_quad={H_q:.10e}, rel_err={abs(H_c-H_q)/H_c:.2e}")

for t_val in [1.0, 10.9]:
    G_c = float(verify_s4.compute_G_generic(arb(t_val), k1_a, k2_a, c0_a, c1_a, c2_a).mid())
    G_q = G_exact_quad(t_val)
    H_c = float(verify_s4.compute_H_generic(arb(t_val), k1_a, k2_a, c0_a, c1_a, c2_a).mid())
    H_sw = H_direct_Sw_quad(t_val)
    print(f"t={t_val:5.2f}: G_code={G_c:.10e}, G_quad={G_q:.10e}, rel_err={abs(G_c-G_q)/G_c:.2e}")
    print(f"t={t_val:5.2f}: H_code={H_c:.10e}, H_direct_Sw={H_sw:.10e}, rel_err={abs(H_c-H_sw)/H_c:.2e}")

# Also print Item 4 results!
def h_func(s):
    val, _ = integrate.quad(p_tilde, s, 1.0, epsabs=1e-14, epsrel=1e-14)
    return val

I1_quad, _ = integrate.quad(lambda s: 0.5 * p_tilde(s)**2, 0.0, 1.0, epsabs=1e-14, epsrel=1e-14)
I0_quad, _ = integrate.quad(lambda s: 0.5 * h_func(s)**2, 0.0, 1.0, epsabs=1e-13, epsrel=1e-13)
lam_f = 43.0 / 20.0
d_f = 646.0
pref_f = lam_f**2 / (4.0 * (lam_f - 1.0))
A_quad = pref_f * I1_quad / d_f
B_quad = pref_f * I0_quad * d_f
q_tan2 = math.tan(math.radians(2.0))
eps_quad = A_quad + B_quad * q_tan2**2
print("\nITEM 4: BACKGROUND PROFILE INTEGRALS")
print(f"Z_quad  = {Z_quad:.12f}")
print(f"h(0)    = {h_func(0.0):.12f}, h(1) = {h_func(1.0):.12f}")
print(f"I1_quad = {I1_quad:.12f}")
print(f"I0_quad = {I0_quad:.12f}")
print(f"A_quad  = {A_quad:.12f} (< 0.010329? {A_quad < 0.010329})")
print(f"B_quad  = {B_quad:.12f} (< 6.265? {B_quad < 6.265})")
print(f"eps(2d) = {eps_quad:.12f} (< 0.01797? {eps_quad < 0.01797})")
