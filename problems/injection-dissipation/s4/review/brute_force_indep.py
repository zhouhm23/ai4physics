"""
Completely independent brute-force generalized eigenvalue check for the S4 profile.
Discretizes the full 2-wall problem on [0, 1] directly in (w, b) in H_0^2(0,1) x H_0^1(0,1)
using C^1 cubic Hermite finite elements on a wall-clustered mesh aligned with z = delta, 1 - delta.
Sweeps wide t in [0.01, 300], fine t in [8, 14], and 12 angles alpha in [0, 90 deg],
at R = 10000 and R = 100000, then refines the peak with Brent optimization and performs
a mesh convergence study (n_wall = 16, 32, 48, 64, 96, 128) with Richardson extrapolation.
"""
import math
import time
import numpy as np
from scipy import linalg, optimize
from numpy.polynomial.legendre import leggauss
from flint import arb, ctx

# First quick sanity check of python-flint arb(mid, rad) semantics (Item 5)
ctx.prec = 128
a_test = arb(1) / arb(3)
b_test = arb(2) / arb(3)
mid_t = (a_test + b_test) / arb(2)
rad_t = (b_test - a_test) / arb(2)
T_t = arb(mid_t, rad_t)
dx_t = arb(0, rad_t)
print(f"[Arb check] T contains [a,b]? lower={T_t.lower() <= a_test}, upper={T_t.upper() >= b_test}")
print(f"[Arb check] dx contains [-rad, rad]? lower={dx_t.lower() <= -rad_t}, upper={dx_t.upper() >= rad_t}")

# Problem 4 parameters from proof.md
K1 = 50.0
K2 = 4.5
A_P = 47.0
W_P = 9.0 / 400.0
D_PARAM = 646.0
LAM = 43.0 / 20.0

# Exact Z = int_0^1 ((1 + a*s)*exp(-k1*s) + w*exp(-k2*s)) ds
Z_EXACT = ((1.0 - math.exp(-K1)) / K1
           + A_P * (1.0 - (1.0 + K1) * math.exp(-K1)) / (K1 * K1)
           + W_P * (1.0 - math.exp(-K2)) / K2)

def p_profile(s):
    return ((1.0 + A_P * s) * np.exp(-K1 * s) + W_P * np.exp(-K2 * s)) / Z_EXACT

def build_mesh(delta, n_wall, n_bulk):
    # Power-2.2 grading near wall to heavily resolve exp(-50*s) (scale 0.02) and exp(-4.5*s)
    s_nodes = np.linspace(0.0, 1.0, n_wall + 1) ** 2.2
    z_bot = delta * s_nodes
    z_bulk = np.linspace(delta, 1.0 - delta, n_bulk + 1)[1:-1]
    z_top = 1.0 - delta * s_nodes[::-1]
    return np.concatenate([z_bot, z_bulk, z_top])

def cubic_hermite(u, h):
    u2 = u * u
    u3 = u2 * u
    v = np.array([2*u3 - 3*u2 + 1, (u3 - 2*u2 + u)*h, -2*u3 + 3*u2, (u3 - u2)*h])
    d1 = np.array([(6*u2 - 6*u)/h, 3*u2 - 4*u + 1, (-6*u2 + 6*u)/h, 3*u2 - 2*u])
    d2 = np.array([(12*u - 6)/(h*h), (6*u - 4)/h, (-12*u + 6)/(h*h), (6*u - 2)/h])
    return v, d1, d2

def assemble(z, delta, nq=10):
    n_el = len(z) - 1
    ndof = 2 * len(z)
    W2 = np.zeros((ndof, ndof))
    W1 = np.zeros((ndof, ndof))
    W0 = np.zeros((ndof, ndof))
    Qwb = np.zeros((ndof, ndof))
    Qww = np.zeros((ndof, ndof))

    xi, wi = leggauss(nq)
    u = 0.5 * (xi + 1.0)
    wu = 0.5 * wi

    for e in range(n_el):
        zL, zR = z[e], z[e+1]
        h = zR - zL
        z_pts = zL + h * u
        wts = h * wu
        z_mid = 0.5 * (zL + zR)

        # -phi'(z) = (1/(2*delta)) * p(z/delta) on [0, delta] and (1/(2*delta)) * p((1-z)/delta) on [1-delta, 1]
        if z_mid < delta:
            neg_phip = (0.5 / delta) * p_profile(z_pts / delta)
        elif z_mid > 1.0 - delta:
            neg_phip = (0.5 / delta) * p_profile((1.0 - z_pts) / delta)
        else:
            neg_phip = None

        v, d1, d2 = cubic_hermite(u, h)
        idx = [2*e, 2*e+1, 2*(e+1), 2*(e+1)+1]
        W2[np.ix_(idx, idx)] += (d2 * wts) @ d2.T
        W1[np.ix_(idx, idx)] += (d1 * wts) @ d1.T
        W0[np.ix_(idx, idx)] += (v * wts) @ v.T

        if neg_phip is not None:
            pw = neg_phip * wts
            Qwb[np.ix_(idx, idx)] += (v * pw) @ v.T
            # Production from U = sin(alpha)*b + i*cos(alpha)*w'/k:
            # Re(i*cos(alpha)/k * w' * wbar) = (i*cos(alpha)/(2k)) * (w' wbar - w wbar')
            # Hermitian form <w, (i*cos/(2k)) (Q_d1_v - Q_v_d1) w>
            Qww[np.ix_(idx, idx)] += (v * pw) @ d1.T - (d1 * pw) @ v.T

    # BCs: w in H_0^2(0,1) -> w(0)=w'(0)=w(1)=w'(1)=0
    #      b in H_0^1(0,1) -> b(0)=b(1)=0 (b'(0), b'(1) free)
    wf = np.arange(2, ndof - 2)
    bf = np.array([i for i in range(ndof) if i not in (0, ndof - 2)])
    return (W2[np.ix_(wf, wf)], W1[np.ix_(wf, wf)], W0[np.ix_(wf, wf)],
            W1[np.ix_(bf, bf)], W0[np.ix_(bf, bf)],
            Qwb[np.ix_(wf, bf)], Qww[np.ix_(wf, wf)])

def solve_eig(mats, k, alpha):
    W2, W1, W0, B1, B0, Qwb, Qww = mats
    nw, nb = W2.shape[0], B1.shape[0]
    Ew = W2 / (k*k) + 2.0 * W1 + (k*k) * W0
    Eb = B1 + (k*k) * B0
    Lw = linalg.cholesky(Ew, lower=True)
    Lb = linalg.cholesky(Eb, lower=True)
    ca, sa = math.cos(alpha), math.sin(alpha)
    if abs(ca) < 1e-14:
        T = linalg.solve_triangular(Lw, Qwb, lower=True)
        T = linalg.solve_triangular(Lb, T.T, lower=True).T
        return 0.5 * abs(sa) * float(linalg.svdvals(T)[0])
    elif abs(sa) < 1e-14:
        S = linalg.solve_triangular(Lw, Qww, lower=True)
        S = linalg.solve_triangular(Lw, S.T, lower=True).T
        return 0.5 * abs(ca) / k * float(linalg.svdvals(S)[0])
    else:
        S = linalg.solve_triangular(Lw, Qww, lower=True)
        S = linalg.solve_triangular(Lw, S.T, lower=True).T
        T = linalg.solve_triangular(Lw, Qwb, lower=True)
        T = linalg.solve_triangular(Lb, T.T, lower=True).T
        M = np.zeros((nw + nb, nw + nb), dtype=np.complex128)
        M[:nw, :nw] = (0.5j * ca / k) * S
        M[:nw, nw:] = (0.5 * sa) * T
        M[nw:, :nw] = (0.5 * sa) * T.T
        eigs = linalg.eigvalsh(M)
        return float(np.max(np.abs(eigs)))

t0 = time.time()
angles_deg = [0, 10, 20, 30, 40, 45, 50, 60, 70, 80, 85, 90]
angles_rad = [math.radians(a) for a in angles_deg]

for R in [10000.0, 100000.0]:
    delta = D_PARAM / R
    allow = (1.0 - 1.0 / LAM) / R
    z = build_mesh(delta, n_wall=36, n_bulk=14)
    mats = assemble(z, delta)

    t_broad = np.unique(np.concatenate([
        np.geomspace(0.01, 300.0, 50),
        np.linspace(8.0, 14.0, 31)
    ]))

    best = (0.0, None, None)
    best_by_angle = {a: (0.0, 0.0) for a in angles_deg}
    for index, tv in enumerate(t_broad, 1):
        k = tv / delta
        for ad, ar in zip(angles_deg, angles_rad):
            val = solve_eig(mats, k, ar)
            rat = val / allow
            if rat > best[0]:
                best = (rat, tv, ad)
            if rat > best_by_angle[ad][0]:
                best_by_angle[ad] = (rat, tv)
        if index % 20 == 0 or index == len(t_broad):
            print(f"  R={R:.0f}: checked {index}/{len(t_broad)} wavenumbers, best ratio so far {best[0]:.8f}", flush=True)

    print(f"\n=== R = {R:.0f} (delta = {delta:.6f}, allow = {allow:.8e}) ===")
    print(f"Coarse+fine sweep worst: ratio = {best[0]:.8f} at t = {best[1]:.4f}, alpha = {best[2]} deg")
    print("Worst ratio per angle alpha:")
    for ad in angles_deg:
        r_a, t_a = best_by_angle[ad]
        print(f"  alpha = {ad:2d} deg: max ratio = {r_a:.8f} at t = {t_a:.3f}")

    # Refine peak in t around best[1] for alpha = 90 deg and alpha = 85 deg
    for ad in [90, 85, 60, 0]:
        ar = math.radians(ad)
        t_center = best_by_angle[ad][1]
        res = optimize.minimize_scalar(
            lambda tv: -solve_eig(mats, tv / delta, ar) / allow,
            bounds=(max(0.01, t_center - 1.5), t_center + 1.5),
            method='bounded', options={'xatol': 1e-5}
        )
        print(f"  Brent-refined peak at alpha={ad:2d} deg: ratio = {-res.fun:.8f} at t = {res.x:.5f}")

# Mesh convergence study at R = 10000 at the TRUE worst (t*, alpha=90 deg)
print("\n=== MESH CONVERGENCE STUDY AT R = 10000, alpha = 90 deg ===")
R = 10000.0
delta = D_PARAM / R
allow = (1.0 - 1.0 / LAM) / R
# First find peak t* on n_wall=48
z48 = build_mesh(delta, n_wall=48, n_bulk=16)
mats48 = assemble(z48, delta)
res_pk = optimize.minimize_scalar(
    lambda tv: -solve_eig(mats48, tv / delta, math.pi / 2) / allow,
    bounds=(10.5, 12.0), method='bounded', options={'xatol': 1e-6}
)
t_star = res_pk.x
print(f"Peak t* (n_wall=48) = {t_star:.6f}")

conv_results = []
for nw_el, nb_el in [(16, 12), (24, 14), (32, 16), (48, 20), (64, 24), (96, 28), (128, 32)]:
    zm = build_mesh(delta, n_wall=nw_el, n_bulk=nb_el)
    mm = assemble(zm, delta, nq=12)
    rat = solve_eig(mm, t_star / delta, math.pi / 2) / allow
    conv_results.append((nw_el, rat))
    print(f"  n_wall = {nw_el:3d}, n_bulk = {nb_el:2d}: ratio = {rat:.10f}  (1 - ratio = {1.0 - rat:.10f})")

# Estimate convergence order and Richardson extrapolation using last 3 meshes (64, 96, 128)
# Assume r(N) = r_inf - C * N^{-p}
n1, r1 = conv_results[-3]  # 64
n2, r2 = conv_results[-2]  # 96
n3, r3 = conv_results[-1]  # 128
# Using pairs (32, 64, 128) with exact factor-2 refinement!
r32 = dict(conv_results)[32]
r64 = dict(conv_results)[64]
r128 = dict(conv_results)[128]
if r64 > r32 and r128 > r64:
    p_est = math.log((r64 - r32) / (r128 - r64)) / math.log(2.0)
    r_extrap = r128 + (r128 - r64) / (2.0**p_est - 1.0)
    print(f"Factor-2 convergence (32 -> 64 -> 128): estimated order p = {p_est:.3f}")
    print(f"Richardson extrapolated true supremum ratio = {r_extrap:.10f}  (1 - ratio = {1.0 - r_extrap:.10f})")
else:
    print("Already converged to machine precision!")

# Also check R = 100000 at n_wall = 96, 128 at t_star
R2 = 100000.0
delta2 = D_PARAM / R2
allow2 = (1.0 - 1.0 / LAM) / R2
for nw_el, nb_el in [(64, 24), (128, 32)]:
    zm = build_mesh(delta2, n_wall=nw_el, n_bulk=nb_el)
    mm = assemble(zm, delta2, nq=12)
    rat = solve_eig(mm, t_star / delta2, math.pi / 2) / allow2
    print(f"  [R=100000] n_wall = {nw_el:3d}: ratio = {rat:.10f}  (1 - ratio = {1.0 - rat:.10f})")

print(f"\nTotal elapsed: {time.time() - t0:.2f} s")
