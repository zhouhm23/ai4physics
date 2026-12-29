"""
Fine brute-force check around the peak (t in [10, 25]) + verification of python-flint arb containment.
"""
import numpy as np
from fractions import Fraction as Q
from flint import arb, ctx
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from brute_force_eig import make_mesh, assemble_matrices, max_ratio_for_k_alpha, d_param, lam

ctx.prec = 128

# 1. Verify python-flint arb(mid, rad) containment semantics
a_q, b_q = Q(121, 100), Q(122, 100)
a = arb(a_q.numerator) / arb(a_q.denominator)
b = arb(b_q.numerator) / arb(b_q.denominator)
mid = (a + b) / arb(2)
rad = (b - a) / arb(2)
T = arb(mid, rad)
print(f"T = {T}, a in T: {a in T}, b in T: {b in T}")
print(f"T.lower() <= a_q? {T.lower() <= a}, T.upper() >= b_q? {T.upper() >= b}")

# 2. Fine scan around peak t in [10, 25] at R=10000 with refined mesh n_wall=40
R = 10000.0
delta = d_param / R
allow = (1.0 - 1.0/lam) / R
z_nodes = make_mesh(delta, n_wall=40, n_bulk=16)
mats = assemble_matrices(z_nodes, delta)

best = (0.0, 0.0, 0.0)
t_scan = np.linspace(10.0, 25.0, 31)
for index, t in enumerate(t_scan, 1):
    val = max_ratio_for_k_alpha(mats, t/delta, np.pi/2)
    r = val / allow
    if r > best[0]:
        best = (r, t, val)
    if index % 10 == 0 or index == len(t_scan):
        print(f"  fine scan {index}/{len(t_scan)}, best ratio so far {best[0]:.6f}", flush=True)
print(f"Fine peak at R=10000, alpha=pi/2: t={best[1]:.2f} (k={best[1]/delta:.2f}), max|P|/E_k={best[2]:.8e}, ratio={best[0]:.6f}")

# Check angle dependence at peak t
t_pk = best[1]
print(f"Angle sweep at t={t_pk:.2f}:")
for deg in [0, 15, 30, 45, 60, 75, 90]:
    val = max_ratio_for_k_alpha(mats, t_pk/delta, np.deg2rad(deg))
    print(f"  alpha={deg:2d} deg: ratio={val/allow:.6f}")

# Check very small k (t = 1e-4, 1e-3) and very large k (t = 500, 1000)
print("Extreme wavenumber checks at R=10000, alpha=pi/2:")
for t_ex in [1e-4, 1e-3, 1e-2, 500.0, 1000.0]:
    val = max_ratio_for_k_alpha(mats, t_ex/delta, np.pi/2)
    print(f"  t={t_ex:8.4f} (k={t_ex/delta:10.4f}): ratio={val/allow:.6f}")
