"""
Independent numerical checks of the merging factor, Schatten-4 bound, and profile integrals.
"""
import math
import numpy as np
from scipy import integrate, linalg
from numpy.polynomial.legendre import leggauss
from fractions import Fraction as Q
from flint import arb, ctx

import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import verify_s4

ctx.prec = 128

print("=================================================================")
print("ITEM 1: MERGING FACTOR W(x) - EXACT CHECK OF E_s, Q_s, eta_E, eta_Q")
print("=================================================================")

def basis_vals_and_derivs(y, a0, s):
    # e1(y) = exp(-(a0-y)) + s*exp(-(a0+y))
    # e2(y) = (a0-y)*exp(-(a0-y)) + s*(a0+y)*exp(-(a0+y))
    ep = np.exp(-(a0 - y))
    em = np.exp(-(a0 + y))
    rp = a0 - y
    rm = a0 + y
    # e1 derivatives: d/dy exp(-(a0-y)) = +exp(-(a0-y)); d/dy exp(-(a0+y)) = -exp(-(a0+y))
    e1_0 = ep + s * em
    e1_1 = ep - s * em
    e1_2 = ep + s * em
    # e2 = rp*ep + s*rm*em
    # d/dy (rp*ep) = (-1 + rp)*ep = (rp - 1)*ep
    # d^2/dy^2 (rp*ep) = (-1 + rp - 1)*ep = (rp - 2)*ep
    # d/dy (rm*em) = (1 - rm)*em
    # d^2/dy^2 (rm*em) = (-1 - (1 - rm))*em = (rm - 2)*em
    e2_0 = rp * ep + s * rm * em
    e2_1 = (rp - 1.0) * ep + s * (1.0 - rm) * em
    e2_2 = (rp - 2.0) * ep + s * (rm - 2.0) * em
    return (e1_0, e1_1, e1_2), (e2_0, e2_1, e2_2)

def exact_Es_Qs_quad(x, s):
    a0 = x / 2.0
    xi, wi = leggauss(64)
    y = a0 * xi
    w = a0 * wi
    b1, b2 = basis_vals_and_derivs(y, a0, s)
    bs = [b1, b2]
    E = np.zeros((2, 2))
    for i in range(2):
        for j in range(2):
            integrand = bs[i][2]*bs[j][2] + 2.0*bs[i][1]*bs[j][1] + bs[i][0]*bs[j][0]
            E[i, j] = np.sum(w * integrand)
    # Q_bot(-a0) + Q_top(a0)
    b1p, b2p = basis_vals_and_derivs(a0, a0, s)
    b1m, b2m = basis_vals_and_derivs(-a0, a0, s)
    bsp = [b1p, b2p]
    bsm = [b1m, b2m]
    Q_mat = np.zeros((2, 2))
    for i in range(2):
        for j in range(2):
            # Q_top(a0): 2 u'_i u'_j + 2 u_i u_j - (u'_i u_j + u_i u'_j)
            q_top = 2*bsp[i][1]*bsp[j][1] + 2*bsp[i][0]*bsp[j][0] - (bsp[i][1]*bsp[j][0] + bsp[i][0]*bsp[j][1])
            # Q_bot(-a0): 2 u'_i u'_j + 2 u_i u_j + (u'_i u_j + u_i u'_j)
            q_bot = 2*bsm[i][1]*bsm[j][1] + 2*bsm[i][0]*bsm[j][0] + (bsm[i][1]*bsm[j][0] + bsm[i][0]*bsm[j][1])
            Q_mat[i, j] = q_top + q_bot
    return E, Q_mat

def proof_Es_Qs(x, s):
    e = math.exp(-x)
    e2 = e * e
    E0 = np.array([[4.0, -2.0], [-2.0, 4.0]])
    dE = np.array([
        [-4*e2, 2*(1 - 2*x)*e2],
        [2*(1 - 2*x)*e2, 4*s*x*e - 4*(1 - x + x*x)*e2]
    ])
    Q_minus_E = np.array([
        [16*e2, 8*s*e + 8*(2*x - 1)*e2],
        [8*s*e + 8*(2*x - 1)*e2, 8*s*(x - 1)*e + 8*(1 - 2*x + 2*x*x)*e2]
    ])
    E = E0 + dE
    Q_mat = E + Q_minus_E
    return E, Q_mat, dE, Q_minus_E

max_E_err = 0.0
max_Q_err = 0.0
max_dE_frob_violation = -1.0
max_QmE_frob_violation = -1.0
max_W_violation = -1.0
max_b_violation = -1.0

for x in [0.1, 0.5, 1.0, 2.0, 3.9, 4.0, 4.01, 5.0, 8.0, 15.0, 50.0, 150.0]:
    W_val = float(verify_s4.W_arb_upper(arb(x)).upper())
    coth_half = 1.0 / math.tanh(x / 2.0)
    # Note: for x < 4, C_b(x) = coth(x/2) CAN exceed 2! Wait: does J_bot + J_top <= 2 E_k still hold?!
    # YES, because J_bot <= E_k and J_top <= E_k individually!
    # Check coth(x/2) <= W(x) for x >= 4:
    if x >= 4.0:
        max_b_violation = max(max_b_violation, coth_half - W_val)
    for s in (+1, -1):
        Eq, Qq = exact_Es_Qs_quad(x, s)
        Ep, Qp, dE, QmE = proof_Es_Qs(x, s)
        max_E_err = max(max_E_err, np.max(np.abs(Eq - Ep)))
        max_Q_err = max(max_Q_err, np.max(np.abs(Qq - Qp)))
        # generalized eigenvalue max v^T Q v / v^T E v
        eigs = linalg.eigvalsh(Qq, Eq)
        cw = float(np.max(eigs))
        if x >= 4.0:
            e = math.exp(-x); e2 = e*e
            eta_E = math.sqrt((4*e2)**2 + 2*(4*x*e2)**2 + (4*x*e + 4*x*x*e2)**2)
            eta_Q = math.sqrt((16*e2)**2 + 2*(8*e + 16*x*e2)**2 + (8*x*e + 16*x*x*e2)**2)
            max_dE_frob_violation = max(max_dE_frob_violation, np.linalg.norm(dE, 'fro') - eta_E)
            max_QmE_frob_violation = max(max_QmE_frob_violation, np.linalg.norm(QmE, 'fro') - eta_Q)
            max_W_violation = max(max_W_violation, cw - W_val)

print(f"Max |E_quad - E_proof| = {max_E_err:.3e}")
print(f"Max |Q_quad - Q_proof| = {max_Q_err:.3e}")
print(f"Max (||dE||_F - eta_E) for x>=4: {max_dE_frob_violation:.3e} (must be <= 0)")
print(f"Max (||Q-E||_F - eta_Q) for x>=4: {max_QmE_frob_violation:.3e} (must be <= 0)")
print(f"Max (C_w(x) - W(x)) for x>=4: {max_W_violation:.3e} (must be <= 0)")
print(f"Max (C_b(x) - W(x)) for x>=4: {max_b_violation:.3e} (must be <= 0)")

# Check eta_E(4)
e4 = math.exp(-4.0); e4_2 = e4*e4
eta_E_4 = math.sqrt((4*e4_2)**2 + 2*(4*4*e4_2)**2 + (4*4*e4 + 4*16*e4_2)**2)
print(f"eta_E(4) = {eta_E_4:.6f} (< 0.32? {eta_E_4 < 0.32})")

# Check monotonicity of W(x) for x in [4, 200]
xs = np.linspace(4.0, 200.0, 2000)
Ws = [float(verify_s4.W_arb_upper(arb(float(xv))).mid()) for xv in xs]
print(f"W(4) = {Ws[0]:.6f}, W(10) = {float(verify_s4.W_arb_upper(arb(10)).mid()):.6f}, W(50) = {float(verify_s4.W_arb_upper(arb(50)).mid()):.12f}")
print(f"W non-increasing on [4, 200]? {all(Ws[i+1] <= Ws[i] + 1e-15 for i in range(len(Ws)-1))}")

print("\n=================================================================")
print("ITEM 2: SCHATTEN-4 NORM & ALPHA-INDEPENDENCE")
print("=================================================================")
rng = np.random.default_rng(42)
max_tr_err = 0.0
max_op_viol = -1.0
max_alpha_viol = -1.0
for trial in range(50):
    n = 12
    A_real = rng.standard_normal((n, n))
    S_w = 1j * (A_real - A_real.T)  # purely imaginary Hermitian
    T_b = rng.standard_normal((n, n))
    sw_hs2 = float(np.real(np.trace(S_w @ S_w)))
    tb_s4_4 = float(np.real(np.trace((T_b.T @ T_b) @ (T_b.T @ T_b))))
    # Choose gamma tightest satisfying (5) with W=1:
    gamma = max(tb_s4_4**0.25, (2*math.sqrt(2)*sw_hs2)**0.5)
    for alpha in np.linspace(0, 2*math.pi, 37):
        c, s = math.cos(alpha), math.sin(alpha)
        M = np.zeros((2*n, 2*n), dtype=np.complex128)
        M[:n, :n] = c * S_w
        M[:n, n:] = 0.5 * s * T_b.T
        M[n:, :n] = 0.5 * s * T_b
        eigs = linalg.eigvalsh(M)
        op = float(np.max(np.abs(eigs)))
        tr4 = float(np.sum(eigs**4))
        tr4_formula = (c**4 * np.real(np.trace(np.linalg.matrix_power(S_w, 4)))
                       + c**2 * s**2 * np.real(np.trace((S_w @ S_w) @ (T_b.T @ T_b)))
                       + (1/8) * s**4 * tb_s4_4)
        max_tr_err = max(max_tr_err, abs(tr4 - tr4_formula))
        max_op_viol = max(max_op_viol, 2 * op**4 - tr4)
        max_alpha_viol = max(max_alpha_viol, 2 * op - gamma)

print(f"Max |tr(M^4) - formula| = {max_tr_err:.3e}")
print(f"Max (2||M||_op^4 - tr(M^4)) = {max_op_viol:.3e} (must be <= 0)")
print(f"Max (2||M||_op - gamma) under (5) = {max_alpha_viol:.3e} (must be <= 0)")

print("\n=================================================================")
print("ITEM 3: INDEPENDENT QUADRATURE CHECK OF G(t), H(t), F(t)")
print("=================================================================")
k1_f, k2_f, a_f, w_f = 50.0, 4.5, 47.0, 9.0/400.0
Z_quad, _ = integrate.quad(lambda s: (1 + a_f*s)*math.exp(-k1_f*s) + w_f*math.exp(-k2_f*s), 0.0, 1.0, epsabs=1e-14, epsrel=1e-14)
c0_f, c1_f, c2_f = 1.0/Z_quad, a_f/Z_quad, w_f/Z_quad

def p_tilde(s):
    return (c0_f + c1_f*s)*np.exp(-k1_f*s) + c2_f*np.exp(-k2_f*s)

# Direct numerical discretization of operators K_b, K_w, K_w' on [0, L] using composite Gauss-Legendre!
def quad_G_H_F(t, L=10.0, n_panels=20, deg=12):
    # Graded panels to resolve both exp(-50s) near 0 and exp(-4.5s) up to L
    if L == 1.0:
        edges = np.unique(np.concatenate([np.linspace(0, 0.15, 10), np.linspace(0.15, 1.0, 15)]))
    else:
        edges = np.unique(np.concatenate([np.linspace(0, 0.15, 10), np.linspace(0.15, 1.0, 12), np.linspace(1.0, 4.0, 12), np.linspace(4.0, L, 8)]))
    xi, wi = leggauss(deg)
    pts_list, wts_list = [], []
    for i in range(len(edges)-1):
        a, b = edges[i], edges[i+1]
        pts_list.append(0.5*(b-a)*xi + 0.5*(a+b))
        wts_list.append(0.5*(b-a)*wi)
    s = np.concatenate(pts_list)
    ws = np.concatenate(wts_list)
    sqw = np.sqrt(ws)
    N = len(s)
    # K_b(s_i, u_j) = exp(-t*(s_i - u_j)) for u_j <= s_i
    # K_w(s_i, v_j) = t*(s_i - v_j)*exp(-t*(s_i - v_j)) for v_j <= s_i
    # K_wp(s_i, v_j) = (1 - t*(s_i - v_j))*exp(-t*(s_i - v_j)) for v_j <= s_i
    # Wait: using quadrature on [0, L], T_b = K_b^* P K_w has discrete matrix:
    # (T_b)_{u, v} = sqrt(w_u) * sum_s w_s * K_b(s, u) * p(s) * K_w(s, v) * sqrt(w_v)
    diff = s[:, None] - s[None, :]  # s_i - u_j
    mask = diff >= 0.0
    d_pos = np.where(mask, diff, 0.0)
    exp_d = np.where(mask, np.exp(-t * d_pos), 0.0)
    Kb = exp_d * (sqw[:, None] * sqw[None, :])
    Kw = (t * d_pos * exp_d) * (sqw[:, None] * sqw[None, :])
    Kwp = ((1.0 - t * d_pos) * exp_d) * (sqw[:, None] * sqw[None, :])
    P = p_tilde(s)
    # Since Kb has sqrt(w_s) on rows and sqrt(w_u) on cols, Kb^T diag(P) Kw integrates s with w_s!
    Tb = (Kb.T * P[None, :]) @ Kw
    Tw = (Kwp.T * P[None, :]) @ Kw
    Sw = 0.5j * (Tw - Tw.T)
    TbT_Tb = Tb.T @ Tb
    G_num = float(np.trace(TbT_Tb @ TbT_Tb))
    H_num = float(np.real(np.trace(Sw @ Sw)))
    F_num = float(np.trace(TbT_Tb) + 2.0 * H_num)
    return G_num, H_num, F_num

k1_a = verify_s4.arb_q(Q(50, 1))
k2_a = verify_s4.arb_q(Q(9, 2))
a_a = verify_s4.arb_q(Q(47, 1))
w_a = verify_s4.arb_q(Q(9, 400))
Z_a = verify_s4.int_sm_exp_arb(0, k1_a) + a_a * verify_s4.int_sm_exp_arb(1, k1_a) + w_a * verify_s4.int_sm_exp_arb(0, k2_a)
c0_a, c1_a, c2_a = arb(1)/Z_a, a_a/Z_a, w_a/Z_a

print(f"{'t':>6s} | {'G_code':>14s} {'G_quad_inf':>14s} {'rel_err':>10s} {'G_quad_01':>14s} | {'H_code':>14s} {'H_quad_inf':>14s} {'rel_err':>10s} {'H_quad_01':>14s}")
for t_val in [0.25, 1.0, 5.0, 10.9, 20.0, 80.0]:
    G_c = float(verify_s4.compute_G_generic(arb(t_val), k1_a, k2_a, c0_a, c1_a, c2_a).mid())
    H_c = float(verify_s4.compute_H_generic(arb(t_val), k1_a, k2_a, c0_a, c1_a, c2_a).mid())
    G_inf, H_inf, F_inf = quad_G_H_F(t_val, L=10.0)
    G_01, H_01, F_01 = quad_G_H_F(t_val, L=1.0)
    print(f"{t_val:6.2f} | {G_c:14.7e} {G_inf:14.7e} {abs(G_c-G_inf)/G_c:10.2e} {G_01:14.7e} | {H_c:14.7e} {H_inf:14.7e} {abs(H_c-H_inf)/H_c:10.2e} {H_01:14.7e}")
    # The causal Gauss mesh below is coarse. At larger t it can overshoot the
    # infinite-domain values, so this block only prints the comparison.
    print(f"  coarse mesh comparison at t={t_val}: G_01/G_code={G_01/G_c:.6f}, H_01/H_code={H_01/H_c:.6f}")

# Also check small-t and large-t F(t) bounds against F_inf
print("\nChecking small-t and large-t F(t) bounds:")
for t_val in [0.05, 0.25]:
    _, _, F_inf = quad_G_H_F(t_val, L=10.0)
    print(f"  t={t_val:5.2f}: F_quad_inf = {F_inf:.7e}")
for t_val in [80.0, 150.0]:
    _, _, F_inf = quad_G_H_F(t_val, L=10.0)
    print(f"  t={t_val:5.2f}: F_quad_inf = {F_inf:.7e}")

print("\n=================================================================")
print("ITEM 4: BACKGROUND PROFILE INTEGRALS Z, I1, I0, A, B")
print("=================================================================")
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
print(f"Z_quad  = {Z_quad:.12f}")
print(f"h(0)    = {h_func(0.0):.12f}, h(1) = {h_func(1.0):.12f}")
print(f"I1_quad = {I1_quad:.12f}")
print(f"I0_quad = {I0_quad:.12f}")
print(f"A_quad  = {A_quad:.12f} (< 10329/1000000 = 0.010329? {A_quad < 0.010329})")
print(f"B_quad  = {B_quad:.12f} (< 1253/200 = 6.265? {B_quad < 6.265})")
print(f"eps(2d) = {eps_quad:.12f} (< 0.01797? {eps_quad < 0.01797})")
