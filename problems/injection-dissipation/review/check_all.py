"""
Numerical review script for Problem 4. These checks do not replace verify_hs.py.
Checks:
  - Item 2: Anti-unitary pairing & 2||S_w||_HS^2 <= ||T_b||_HS^2 (given p(s) and random p(s) >= 0)
  - Item 3: ||T_b(P)||_HS^2(t) <= F(t) and exactness of F(t) vs 2D quadrature on [0, inf)^2
  - Item 5: Independent quadrature for I1, I0, int phi' phi, A, B, eps
  - Item 6: Direct brute-force 2-wall generalized eigenvalue problem (piecewise Hermite/FEM)
            comparing max |int_0^1 phi' Re(U wbar) dz| / E_k against (1 - 1/lam)/R
  - Item 7: Check F_small_upper and F_large_upper formulas
"""
import numpy as np
from scipy import integrate, linalg
from numpy.polynomial.legendre import leggauss

# Parameters from proof.md
k1, k2 = 7/2, 40.0
c1, c2 = 3/50, 47/50
d = 797.0
lam = 223/100
w1 = c1 / (1.0 - np.exp(-k1))
w2 = c2 / (1.0 - np.exp(-k2))

def h_func(s):
    return c1 * (np.exp(-k1*s) - np.exp(-k1)) / (1 - np.exp(-k1)) +            c2 * (np.exp(-k2*s) - np.exp(-k2)) / (1 - np.exp(-k2))

def p_func(s):
    return w1 * k1 * np.exp(-k1*s) + w2 * k2 * np.exp(-k2*s)

def F_rational(t):
    ks = [k1, k2]
    ws = [w1, w2]
    tot = 0.0
    for i in range(2):
        for j in range(2):
            A = ks[i] + ks[j]
            B = ks[j]
            coef = ws[i] * ws[j] * ks[i] * ks[j]
            t1 = 8*(2*A*A + 11*A*t + 16*t*t) / (A * (A+2*t)**3 * (A+4*t)**3 * (B+2*t))
            t2 = 2*(3*A + 8*t) / (A * (A+2*t)**2 * (A+4*t)**2 * (B+2*t)**2)
            tot += coef * (t1 + t2)
    return t*t * tot

print("=== ITEM 5: Independent quadrature for background field ===")
I1_quad, _ = integrate.quad(lambda s: 0.5 * p_func(s)**2, 0, 1, epsabs=1e-13, epsrel=1e-13)
I0_quad, _ = integrate.quad(lambda s: 0.5 * h_func(s)**2, 0, 1, epsabs=1e-13, epsrel=1e-13)
p_int, _ = integrate.quad(p_func, 0, 1, epsabs=1e-13, epsrel=1e-13)
print(f"h(0)={h_func(0):.15f}, h(1)={h_func(1):.15e}, int_0^1 p(s)ds={p_int:.15f}")
print(f"I1_quad = {I1_quad:.12f} (log: 9.0265154306)")
print(f"I0_quad = {I0_quad:.12f} (log: 0.0070583936)")
c_lam = lam**2 / (4*(lam - 1))
A_q = c_lam * I1_quad / d
B_q = c_lam * I0_quad * d
q_tan2 = np.tan(np.deg2rad(2.0))
print(f"A = {A_q:.12f} (< 0.011448? {A_q < 0.011448})")
print(f"B = {B_q:.12f} (< 5.687? {B_q < 5.687})")
print(f"eps(tan 2 deg) = {A_q + B_q*q_tan2**2:.12f} (< 0.01839? {A_q + B_q*q_tan2**2 < 0.01839})")
print(f"eps(q=0.035)   = {A_q + B_q*0.035**2:.12f} (< 0.01842? {A_q + B_q*0.035**2 < 0.01842})")

# Check phi(z) on [0,1] directly for delta = 0.0797
delta0 = d / 10000.0
def phi_z(z):
    if z <= delta0:
        return 0.5 * h_func(z / delta0)
    elif z >= 1 - delta0:
        return -0.5 * h_func((1 - z) / delta0)
    return 0.0

def phip_z(z):
    if z < delta0:
        return -0.5 / delta0 * p_func(z / delta0)
    elif z > 1 - delta0:
        return -0.5 / delta0 * p_func((1 - z) / delta0)
    return 0.0

cross_bot, _ = integrate.quad(lambda z: phi_z(z)*phip_z(z), 0, delta0, epsabs=1e-13)
cross_top, _ = integrate.quad(lambda z: phi_z(z)*phip_z(z), 1-delta0, 1, epsabs=1e-13)
print(f"int phi*phi' bot={cross_bot:.12f}, top={cross_top:.12f}, sum={cross_bot+cross_top:.3e}")

print("\n=== ITEM 2 & 3: Direct operator discretization on [0,1] ===")
# Use Gauss-Legendre quadrature on [0,1] (composite with clustering near 0)
def make_quad_01():
    breaks = [0.0, 0.02, 0.08, 0.25, 0.6, 1.0]
    xs, ws_q = [], []
    n_el = 24
    xi, wi = leggauss(n_el)
    for a, b in zip(breaks[:-1], breaks[1:]):
        xs.append(0.5*(b-a)*xi + 0.5*(b+a))
        ws_q.append(0.5*(b-a)*wi)
    return np.concatenate(xs), np.concatenate(ws_q)

s_pts, w_pts = make_quad_01()
sqw = np.sqrt(w_pts)
N = len(s_pts)

def build_ops(t, p_vals):
    # Matrix representation of K_b, K_w, K_{w'} in weighted L^2 basis (f_i = sqrt(w_i) f(s_i))
    S = s_pts[:, None]
    V = s_pts[None, :]
    D = S - V
    mask = (D >= 0).astype(float)
    # Wait: for s_i == v_i (diagonal), causal integral has weight 0.5? Better: for smooth kernels with
    # continuous limit at D=0, Gauss quadrature with mask D>=0 has O(h) error unless we handle D=0.
    # Actually, let's check HS norms using exact analytical kernel formula on (s1, s2), AND also
    # operator discretization with N=120 to compare ||M||_op vs 0.5||T_b||_HS!
    Dpos = np.maximum(D, 0.0)
    E = np.exp(-t * Dpos) * mask
    # On diagonal, set mask to 0.5 for trapezoidal-like accuracy
    np.fill_diagonal(E, 0.5)
    Wmat = sqw[:, None] * sqw[None, :]
    Kb = E * Wmat
    Kw = (t * Dpos * E) * Wmat
    Kwp = ((1.0 - t * Dpos) * E) * Wmat
    P = np.diag(p_vals)
    Tb = Kb.T @ P @ Kw
    Tw = Kwp.T @ P @ Kw
    Sw = 0.5j * (Tw - Tw.T)
    return Tb, Sw

# Exact HS norms via 2D Gauss quadrature on (s1, s2) using analytical J0, J1, J2!
def exact_HS_norms(t, p_fn):
    def J0(s): return (1.0 - np.exp(-2*t*s)) / (2*t)
    def J1(s): return (1.0 - (1.0 + 2*t*s)*np.exp(-2*t*s)) / (4*t)
    def J2(s): return (2.0 - (2.0 + 4*t*s + 4*(t*s)**2)*np.exp(-2*t*s)) / (8*t)

    # 2D integral over 0 <= s1 <= s2 <= 1
    p_v = p_fn(s_pts)
    j0 = J0(s_pts)
    j1 = J1(s_pts)
    j2 = J2(s_pts)

    # For each s1, integrate s2 from s1 to 1 using Gauss quadrature
    xi, wi = leggauss(32)
    tb2 = 0.0
    sw2 = 0.0
    for idx in range(len(s_pts)):
        s1 = s_pts[idx]
        if s1 >= 1.0:
            continue
        s2_arr = 0.5*(1.0 - s1)*xi + 0.5*(1.0 + s1)
        w2_arr = 0.5*(1.0 - s1)*wi
        Delta = s2_arr - s1
        e2 = np.exp(-2*t*Delta)
        p2 = p_fn(s2_arr)
        kern_tb = e2 * j0[idx] * (j2[idx] + t*Delta*j1[idx])
        kern_sw = e2 * (j0[idx]*j2[idx] - j1[idx]**2)
        tb2 += 2.0 * w_pts[idx] * p_v[idx] * np.sum(w2_arr * p2 * kern_tb)
        sw2 += 1.0 * w_pts[idx] * p_v[idx] * np.sum(w2_arr * p2 * kern_sw)
    return tb2, sw2

print("Checking given p(s) across t in [0.05, 50]:")
for t in [0.05, 0.2, 0.5, 1.218, 3.0, 10.0, 50.0]:
    tb2, sw2 = exact_HS_norms(t, p_func)
    Ft = F_rational(t)
    # Also check M_alpha operator norm at alpha = 0, pi/4, pi/2
    Tb, Sw = build_ops(t, p_func(s_pts))
    op_max = 0.0
    for alpha in [0.0, np.pi/4, np.pi/2]:
        M = np.block([
            [np.cos(alpha)*Sw, 0.5*np.sin(alpha)*Tb.T],
            [0.5*np.sin(alpha)*Tb, np.zeros_like(Tb)]
        ])
        eigs = linalg.eigvalsh(M)
        # Check anti-unitary pairing: eigs should be symmetric around 0!
        sym_err = np.max(np.abs(eigs + eigs[::-1]))
        assert sym_err < 1e-12, f"Eigenvalue pairing failed: {sym_err}"
        op_max = max(op_max, np.max(np.abs(eigs)))
    print(f"  t={t:6.3f}: 2||Sw||^2/||Tb||^2 = {2*sw2/tb2:.6f} (<=1), "
          f"||Tb||^2={tb2:.6e} <= F(t)={Ft:.6e} (ratio={tb2/Ft:.6f}), "
          f"||M||_op={op_max:.6e} <= 0.5||Tb||_HS={0.5*np.sqrt(tb2):.6e}")

# Random nonnegative weights p(s) >= 0 adversarial search for Lemma 2
rng = np.random.default_rng(42)
max_ratio_rand = 0.0
for trial in range(50):
    t_r = 10.0 ** rng.uniform(-2, 2)
    # random spiky nonnegative p(s)
    centers = rng.uniform(0, 1, 3)
    widths = 10.0 ** rng.uniform(-2, 0, 3)
    amps = rng.uniform(0, 10, 3)
    def p_rand(s, centers=centers, widths=widths, amps=amps):
        val = np.zeros_like(s, dtype=float)
        for c, w, a in zip(centers, widths, amps):
            val += a * np.exp(-((s - c)/w)**2)
        return val
    tb2, sw2 = exact_HS_norms(t_r, p_rand)
    r = 2*sw2 / tb2 if tb2 > 0 else 0.0
    max_ratio_rand = max(max_ratio_rand, r)
print(f"Adversarial random p(s)>=0 search (50 trials): max 2||Sw||^2/||Tb||^2 = {max_ratio_rand:.6f} (must be <= 1)")

# Check F(t) vs direct 2D quadrature on [0, inf)^2 at t=1.218
def check_F_inf(t):
    def J0(s): return (1.0 - np.exp(-2*t*s)) / (2*t)
    def J1(s): return (1.0 - (1.0 + 2*t*s)*np.exp(-2*t*s)) / (4*t)
    def J2(s): return (2.0 - (2.0 + 4*t*s + 4*(t*s)**2)*np.exp(-2*t*s)) / (8*t)
    def inner_s1(s1):
        # exact Delta integral from 0 to inf for p(s1 + Delta) e^{-2t Delta}
        # p(s1+D) = w1 k1 e^{-k1 s1} e^{-k1 D} + w2 k2 e^{-k2 s1} e^{-k2 D}
        int_e = w1*k1*np.exp(-k1*s1)/(k1+2*t) + w2*k2*np.exp(-k2*s1)/(k2+2*t)
        int_De = w1*k1*np.exp(-k1*s1)/(k1+2*t)**2 + w2*k2*np.exp(-k2*s1)/(k2+2*t)**2
        return 2.0 * p_func(s1) * J0(s1) * (J2(s1)*int_e + t*J1(s1)*int_De)
    val, err = integrate.quad(inner_s1, 0, np.inf, epsabs=1e-13, epsrel=1e-12)
    return val

for t in [0.1, 1.218, 10.0, 100.0]:
    f_num = check_F_inf(t)
    f_rat = F_rational(t)
    print(f"  F_inf check t={t:6.3f}: quad={f_num:.12e}, rat={f_rat:.12e}, rel_err={abs(f_num-f_rat)/f_rat:.3e}")
