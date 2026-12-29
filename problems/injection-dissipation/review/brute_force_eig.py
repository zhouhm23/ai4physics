"""
Independent brute-force 2-wall generalized eigenvalue check (Check Item 6).
Directly discretizes w in H_0^2(0,1) (C^1 cubic Hermite FEM) and b in H_0^1(0,1) (C^0 cubic Hermite/Lagrange FEM)
on a mesh aligned with z = delta and z = 1 - delta, refined near the walls.
No causal convolutions, no (F, B), no HS norm, no merging factor!
Computes max |int_0^1 phi'(z) Re(U(z) wbar(z)) dz| / E_k and compares to (1 - 1/lam)/R.
"""
import numpy as np
from scipy import linalg
from numpy.polynomial.legendre import leggauss

k1, k2 = 7/2, 40.0
c1, c2 = 3/50, 47/50
d_param = 797.0
lam = 223/100
w1 = c1 / (1.0 - np.exp(-k1))
w2 = c2 / (1.0 - np.exp(-k2))

def p_func(s):
    return w1 * k1 * np.exp(-k1*s) + w2 * k2 * np.exp(-k2*s)

def make_mesh(delta, n_wall=24, n_bulk=12):
    # Clustered mesh in [0, delta] to resolve exp(-40*s) (scale s ~ 0.025) and exp(-3.5*s)
    # Use graded nodes s_j = (j / n_wall)^2 on [0, 1]
    s_nodes = (np.linspace(0.0, 1.0, n_wall + 1)) ** 2
    z_bot = delta * s_nodes
    z_bulk = np.linspace(delta, 1.0 - delta, n_bulk + 1)[1:-1]
    z_top = 1.0 - delta * s_nodes[::-1]
    z = np.concatenate([z_bot, z_bulk, z_top])
    return z

# Cubic Hermite basis on reference interval [0, 1]:
# H00(u) = 2u^3 - 3u^2 + 1  (val=1 at 0)
# H10(u) = u^3 - 2u^2 + u   (deriv=1 at 0)
# H01(u) = -2u^3 + 3u^2     (val=1 at 1)
# H11(u) = u^3 - u^2        (deriv=1 at 1)
def hermite_eval(u, h):
    # Returns values, 1st derivs (w.r.t z), 2nd derivs (w.r.t z) for 4 basis functions
    # DOFs: [w_L, w'_L, w_R, w'_R]
    u2 = u * u
    u3 = u2 * u
    val = np.array([
        2*u3 - 3*u2 + 1,
        (u3 - 2*u2 + u) * h,
        -2*u3 + 3*u2,
        (u3 - u2) * h
    ])
    d1 = np.array([
        (6*u2 - 6*u) / h,
        3*u2 - 4*u + 1,
        (-6*u2 + 6*u) / h,
        3*u2 - 2*u
    ])
    d2 = np.array([
        (12*u - 6) / (h*h),
        (6*u - 4) / h,
        (-12*u + 6) / (h*h),
        (6*u - 2) / h
    ])
    return val, d1, d2

# Use the same C^1 cubic Hermite basis for b (which is a subspace of H_0^1 with b(0)=b(1)=0, b'(0),b'(1) free)
# That makes assembly super clean and 4th-order accurate!
def assemble_matrices(z_nodes, delta):
    n_el = len(z_nodes) - 1
    n_nd = len(z_nodes)
    # Total DOFs before BCs: 2*n_nd (val, deriv at each node)
    ndof = 2 * n_nd
    # Precompute elemental matrices independent of k, alpha:
    # For w: W2 = int |w''|^2, W1 = int |w'|^2, W0 = int |w|^2
    # For b: B1 = int |b'|^2, B0 = int |b|^2 (same as W1, W0!)
    # For production:
    #   Q_wb = int (-phi'(z)) w_i b_j dz  (real symmetric)
    #   Q_ww = int (-phi'(z)) (w_i w'_j - w'_i w_j) dz  (real skew-symmetric, so i * Q_ww is Hermitian!)
    W2 = np.zeros((ndof, ndof))
    W1 = np.zeros((ndof, ndof))
    W0 = np.zeros((ndof, ndof))
    Q_wb = np.zeros((ndof, ndof))
    Q_ww = np.zeros((ndof, ndof))

    xi, wi = leggauss(8)
    u_q = 0.5 * (xi + 1.0)
    w_q = 0.5 * wi

    for e in range(n_el):
        zL, zR = z_nodes[e], z_nodes[e+1]
        h = zR - zL
        z_mid = 0.5 * (zL + zR)
        z_pts = zL + h * u_q
        wts = h * w_q

        # Evaluate -phi'(z) on element (exact since z=delta and z=1-delta are nodes)
        if z_mid < delta:
            neg_phip = 0.5 / delta * p_func(z_pts / delta)
        elif z_mid > 1.0 - delta:
            neg_phip = 0.5 / delta * p_func((1.0 - z_pts) / delta)
        else:
            neg_phip = np.zeros_like(z_pts)

        val, d1, d2 = hermite_eval(u_q, h)  # shape (4, nq)
        idx = [2*e, 2*e+1, 2*(e+1), 2*(e+1)+1]

        eW2 = (d2 * wts) @ d2.T
        eW1 = (d1 * wts) @ d1.T
        eW0 = (val * wts) @ val.T
        W2[np.ix_(idx, idx)] += eW2
        W1[np.ix_(idx, idx)] += eW1
        W0[np.ix_(idx, idx)] += eW0

        if np.any(neg_phip > 0):
            pw = neg_phip * wts
            eQwb = (val * pw) @ val.T
            eQww = (val * pw) @ d1.T - (d1 * pw) @ val.T
            Q_wb[np.ix_(idx, idx)] += eQwb
            Q_ww[np.ix_(idx, idx)] += eQww

    # Apply Dirichlet BCs:
    # For w in H_0^2(0,1): w(0)=w'(0)=w(1)=w'(1)=0 -> drop DOFs 0, 1, ndof-2, ndof-1
    w_free = np.arange(2, ndof - 2)
    # For b in H_0^1(0,1): b(0)=b(1)=0 -> drop DOFs 0, ndof-2 (keep b'(0)=1, b'(1)=ndof-1)
    b_free = np.array([i for i in range(ndof) if i not in (0, ndof - 2)])

    return (W2[np.ix_(w_free, w_free)],
            W1[np.ix_(w_free, w_free)],
            W0[np.ix_(w_free, w_free)],
            W1[np.ix_(b_free, b_free)],
            W0[np.ix_(b_free, b_free)],
            Q_wb[np.ix_(w_free, b_free)],
            Q_ww[np.ix_(w_free, w_free)])

def max_ratio_for_k_alpha(mats, k, alpha):
    W2, W1, W0, B1, B0, Q_wb, Q_ww = mats
    nw = W2.shape[0]
    nb = B1.shape[0]
    Ew = W2 / (k*k) + 2.0 * W1 + (k*k) * W0
    Eb = B1 + (k*k) * B0

    # Fast exact computation via Cholesky of Ew and Eb!
    Lw = linalg.cholesky(Ew, lower=True)
    Lb = linalg.cholesky(Eb, lower=True)
    # Transform P into orthonormal energy coordinates:
    # P_ww = (i cos(alpha) / (2k)) Lw^{-1} Q_ww Lw^{-T}
    # P_wb = (sin(alpha) / 2) Lw^{-1} Q_wb Lb^{-T}
    if abs(np.cos(alpha)) < 1e-14:
        # Pure sin(alpha) = +-1: block off-diagonal -> max eig = max singular value of P_wb!
        T = linalg.solve_triangular(Lw, Q_wb, lower=True)
        T = linalg.solve_triangular(Lb, T.T, lower=True).T
        smax = linalg.svdvals(T)[0]
        return 0.5 * abs(np.sin(alpha)) * smax
    elif abs(np.sin(alpha)) < 1e-14:
        # Pure cos(alpha) = +-1: Hermitian purely imaginary skew matrix
        S = linalg.solve_triangular(Lw, Q_ww, lower=True)
        S = linalg.solve_triangular(Lw, S.T, lower=True).T
        # eigenvalues of i*S are real and come in +- pairs; singular values of S equal |eig(iS)|!
        smax = linalg.svdvals(S)[0]
        return 0.5 * abs(np.cos(alpha)) / k * smax
    else:
        S = linalg.solve_triangular(Lw, Q_ww, lower=True)
        S = linalg.solve_triangular(Lw, S.T, lower=True).T
        T = linalg.solve_triangular(Lw, Q_wb, lower=True)
        T = linalg.solve_triangular(Lb, T.T, lower=True).T
        M = np.zeros((nw + nb, nw + nb), dtype=np.complex128)
        M[:nw, :nw] = (0.5j * np.cos(alpha) / k) * S
        M[:nw, nw:] = (0.5 * np.sin(alpha)) * T
        M[nw:, :nw] = (0.5 * np.sin(alpha)) * T.T
        eigs = linalg.eigvalsh(M)
        return float(np.max(np.abs(eigs)))

def main():
    for R in [10000.0, 100000.0]:
        delta = d_param / R
        allow = (1.0 - 1.0/lam) / R
        print(f"\n=== Brute-force 2-wall eigenvalue check: R={R:.0f}, delta={delta:.6f}, allowance=(1-1/lam)/R={allow:.8e} ===")
        z_nodes = make_mesh(delta, n_wall=28, n_bulk=12)
        mats = assemble_matrices(z_nodes, delta)

        # Sweep t = k*delta from 0.01 to 300 (log-spaced + extra points near t=1.218 and t=10)
        t_vals = np.unique(np.concatenate([
            np.geomspace(0.01, 300.0, 60),
            np.linspace(0.5, 2.5, 21),
            np.linspace(5.0, 20.0, 16)
        ]))
        alphas = [0.0, np.pi/8, np.pi/4, 3*np.pi/8, np.pi/2]

        best_ratio = 0.0
        best_info = None
        for index, t in enumerate(t_vals, 1):
            k = t / delta
            for alpha in alphas:
                val = max_ratio_for_k_alpha(mats, k, alpha)
                ratio = val / allow
                if ratio > best_ratio:
                    best_ratio = ratio
                    best_info = (t, k, alpha, val)
            if index % 20 == 0 or index == len(t_vals):
                print(f"  checked {index}/{len(t_vals)} wavenumbers, best ratio so far {best_ratio:.6f}", flush=True)

        t_b, k_b, a_b, v_b = best_info
        print(f"Worst across {len(t_vals)} wavenumbers x {len(alphas)} angles:")
        print(f"  t={t_b:.4f}, k={k_b:.4f}, alpha={a_b:.4f} rad ({np.rad2deg(a_b):.1f} deg)")
        print(f"  max |P|/E_k = {v_b:.8e}, allowance = {allow:.8e}, ratio = {best_ratio:.6f} (< 1? {best_ratio < 1.0})")

        # Print profile at alpha = pi/2 (streamwise rolls, usually dominant) and alpha = 0 (2D spanwise)
        print("  Selected (t, k) values at alpha=pi/2 and alpha=0:")
        for t_s in [0.1, 0.5, 1.218, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0]:
            k_s = t_s / delta
            v_pi2 = max_ratio_for_k_alpha(mats, k_s, np.pi/2)
            v_0 = max_ratio_for_k_alpha(mats, k_s, 0.0)
            print(f"    t={t_s:6.3f} (k={k_s:8.2f}): alpha=pi/2 ratio={v_pi2/allow:.6f}, alpha=0 ratio={v_0/allow:.6f}")

    # Mesh convergence check at one interior wavenumber for R=10000
    delta = d_param / 10000.0
    allow = (1.0 - 1.0/lam) / 10000.0
    print("\n=== Mesh convergence check at R=10000, t=10.0, alpha=pi/2 ===")
    for nw_el in [16, 28, 48]:
        z_m = make_mesh(delta, n_wall=nw_el, n_bulk=16)
        mats_m = assemble_matrices(z_m, delta)
        v = max_ratio_for_k_alpha(mats_m, 10.0/delta, np.pi/2)
        print(f"  n_wall={nw_el:2d}: max|P|/E_k = {v:.10e}, ratio = {v/allow:.8f}")


if __name__ == "__main__":
    main()

