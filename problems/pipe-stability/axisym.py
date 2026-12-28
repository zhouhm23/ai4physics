"""Validated energy exclusion for axisymmetric pipe modes.

The script checks that the normalized shooting determinant D does not vanish
for 0 <= k <= 13 and 0 <= p <= 150.  The unnormalized wall determinant equals
k**2 * D, and k = 0 is excluded separately because the production term vanishes.
Taylor models in (k, p) are propagated by a radial Taylor method.  Run without -O.

Environment recorded by the accompanying note: Python 3.12.3, python-flint 0.9.0.
"""
from fractions import Fraction
from multiprocessing import Pool
from flint import acb, arb, ctx
import os
import sys

from energy import (
    TM, t_add, t_neg, t_sub, t_scale, t_mul, split_interval, as_arb,
)

if not __debug__:
    raise RuntimeError('run without -O')

ctx.prec = 128

PORDER = 5
R0 = acb('0.5')
H = acb('0.04')
TAYLOR_N = 28
JSER = 36
RSTAR = 150
KMAX = 13
DIM = 5


def series_tm(kind, ktm, ptm, dk, dp):
    """Normalized Frobenius coefficients through JSER+1."""
    J = JSER
    Uh = [TM.const(0) for _ in range(J + 2)]
    Wh = [TM.const(0) for _ in range(J + 2)]
    P = [TM.const(0) for _ in range(J + 2)]
    if kind == 'A':
        Wh[0] = TM.const(1)
        P[0] = TM.const(0)
    elif kind == 'B':
        Wh[0] = TM.const(0)
        P[0] = TM.const(1)
    else:
        raise ValueError(kind)
    Uh[0] = t_scale(Wh[0], acb(-0.5j))
    k2 = t_mul(ktm, ktm, dk, dp)
    for j in range(0, J + 1):
        if j == 0:
            src = TM.const(0)
        else:
            src = t_scale(t_mul(ptm, t_mul(ktm, Uh[j - 1], dk, dp), dk, dp), 1)
        if kind == 'A':
            axial = t_add(t_sub(t_mul(k2, Wh[j], dk, dp), src),
                          t_mul(t_scale(ktm, acb(1j)), P[j], dk, dp))
        else:
            axial = t_add(t_sub(t_mul(k2, Wh[j], dk, dp), src),
                          t_scale(P[j], acb(1j)))
        Wh[j + 1] = t_scale(axial, 1 / acb(4 * (j + 1) ** 2))
        Uh[j + 1] = t_scale(Wh[j + 1], acb(-0.5j) / (j + 2))
        jj = j + 1
        if jj <= J + 1:
            radial_u = t_sub(t_scale(Uh[jj], 4 * jj * (jj + 1)),
                             t_mul(k2, Uh[jj - 1], dk, dp))
            if kind == 'A':
                radial = t_add(t_mul(ktm, radial_u, dk, dp),
                               t_mul(ptm, Wh[jj - 1], dk, dp))
            else:
                radial = t_add(t_mul(k2, radial_u, dk, dp),
                               t_mul(t_mul(ptm, ktm, dk, dp), Wh[jj - 1], dk, dp))
            P[jj] = t_scale(radial, 1 / acb(2 * jj))
    return Uh, Wh, P


def eval_series(r, coeffs):
    Uh, Wh, P = coeffs
    ur = TM.const(0)
    dur = TM.const(0)
    uz = TM.const(0)
    duz = TM.const(0)
    pi = TM.const(0)
    for j in range(JSER + 1):
        pu = 2 * j + 1
        ur = t_add(ur, t_scale(Uh[j], r ** pu))
        dur = t_add(dur, t_scale(Uh[j], pu * r ** (pu - 1)))
        pz = 2 * j
        uz = t_add(uz, t_scale(Wh[j], r ** pz))
        if j >= 1:
            duz = t_add(duz, t_scale(Wh[j], pz * r ** (pz - 1)))
        pi = t_add(pi, t_scale(P[j], r ** pz))
    return [ur, dur, uz, duz, pi]


def majorant_tail(kind, kmax, pmax, r):
    """Uniform bound on the omitted normalized tail."""
    kmax = arb(kmax)
    pmax = arb(pmax)
    rr = arb(r)
    JMAX = JSER + 28
    MU = [arb(0) for _ in range(JMAX + 2)]
    MW = [arb(0) for _ in range(JMAX + 2)]
    MP = [arb(0) for _ in range(JMAX + 2)]
    if kind == 'A':
        MW[0] = arb(1)
        MP[0] = arb(0)
    else:
        MW[0] = arb(0)
        MP[0] = arb(1)
    MU[0] = MW[0] / 2
    for j in range(0, JMAX + 1):
        src = arb(0) if j == 0 else pmax * kmax * MU[j - 1]
        if kind == 'A':
            axial = kmax * kmax * MW[j] + src + kmax * MP[j]
        else:
            axial = kmax * kmax * MW[j] + src + MP[j]
        MW[j + 1] = axial / (4 * (j + 1) ** 2)
        MU[j + 1] = MW[j + 1] / (2 * (j + 2))
        jj = j + 1
        if jj <= JMAX + 1:
            radial_u = 4 * jj * (jj + 1) * MU[jj] + kmax * kmax * MU[jj - 1]
            if kind == 'A':
                radial = kmax * radial_u + pmax * MW[jj - 1]
            else:
                radial = kmax * kmax * radial_u + pmax * kmax * MW[jj - 1]
            MP[jj] = radial / (2 * jj)
    tail = arb(0)
    dtail = arb(0)
    for j in range(JSER + 1, JMAX + 1):
        pu = 2 * j + 1
        pz = 2 * j
        tail += MU[j] * rr ** pu + (MW[j] + MP[j]) * rr ** pz
        dtail += MU[j] * pu * rr ** (pu - 1)
        if j >= 1:
            dtail += MW[j] * pz * rr ** (pz - 1)
    ratio = arb(0)
    for seq in (MU, MW, MP):
        if seq[JMAX] > 0:
            ratio = ratio.max(seq[JMAX + 1] / seq[JMAX])
    step = rr * rr * ratio
    assert step < arb('0.5')
    geom = step / (1 - step)
    last = (MU[JMAX + 1] + MW[JMAX + 1] + MP[JMAX + 1]) * rr ** (2 * (JMAX + 1))
    tail = tail + (tail + last) * geom
    dtail = dtail + (dtail + arb(4 * (JMAX + 3)) * last / rr) * geom
    return tail.upper(), dtail.upper()


def lipschitz(kind, rmin, rmax, kmax, pmax):
    """Infinity-norm growth bound for one normalized first-order system."""
    rmin = arb(rmin)
    rmax = arb(rmax)
    kmax = arb(kmax)
    pmax = arb(pmax)
    ur_dd = 1 / rmin + 1 / rmin ** 2 + 1
    if kind == 'A':
        uz_dd = kmax + pmax * rmax * kmax + 1 / rmin + kmax ** 2
        lap = ur_dd + 1 / rmin + 1 / rmin ** 2 + kmax ** 2
        dpi = kmax * lap + pmax * rmax
    else:
        uz_dd = 1 + pmax * rmax * kmax + 1 / rmin + kmax ** 2
        lap = ur_dd + 1 / rmin + 1 / rmin ** 2 + kmax ** 2
        dpi = kmax ** 2 * lap + pmax * rmax * kmax
    return ur_dd.max(uz_dd).max(dpi).max(arb(1)).upper()


def taylor_coeffs(kind, y, r, ktm, ptm, dk, dp):
    coef = [[TM.const(0) for _ in range(DIM)] for _ in range(TAYLOR_N + 1)]
    for d in range(DIM):
        coef[0][d] = y[d]
    inv = [acb((-1) ** m) / r ** (m + 1) for m in range(TAYLOR_N + 1)]
    inv2 = [acb((m + 1) * (-1) ** m) / r ** (m + 2) for m in range(TAYLOR_N + 1)]

    def conv_scalar(tms, scalars, m):
        s = TM.const(0)
        for j in range(m + 1):
            s = t_add(s, t_scale(tms[j], scalars[m - j]))
        return s

    def times_r(values, m):
        out = t_scale(values[m], r)
        if m:
            out = t_add(out, values[m - 1])
        return out

    for m in range(TAYLOR_N):
        ur = [coef[j][0] for j in range(m + 1)]
        sr = [coef[j][1] for j in range(m + 1)]
        uz = [coef[j][2] for j in range(m + 1)]
        sz = [coef[j][3] for j in range(m + 1)]
        pi = [coef[j][4] for j in range(m + 1)]
        k2 = t_mul(ktm, ktm, dk, dp)
        ur_dd = t_add(t_add(t_scale(conv_scalar(sr, inv, m), -1),
                            conv_scalar(ur, inv2, m)),
                      t_scale(sz[m], acb(-1j)))
        lap = t_sub(t_sub(t_add(ur_dd, conv_scalar(sr, inv, m)),
                          conv_scalar(ur, inv2, m)),
                    t_mul(ur[m], k2, dk, dp))
        rur = times_r(ur, m)
        ruz = times_r(uz, m)
        if kind == 'A':
            uz_dd = t_add(t_sub(t_sub(
                t_mul(pi[m], t_scale(ktm, acb(1j)), dk, dp),
                t_mul(t_mul(rur, ptm, dk, dp), ktm, dk, dp)),
                conv_scalar(sz, inv, m)),
                t_mul(uz[m], k2, dk, dp))
            dpi = t_add(t_mul(lap, ktm, dk, dp), t_mul(ruz, ptm, dk, dp))
        else:
            uz_dd = t_add(t_sub(t_sub(
                t_scale(pi[m], acb(1j)),
                t_mul(t_mul(rur, ptm, dk, dp), ktm, dk, dp)),
                conv_scalar(sz, inv, m)),
                t_mul(uz[m], k2, dk, dp))
            dpi = t_add(t_mul(lap, k2, dk, dp),
                        t_mul(t_mul(ruz, ptm, dk, dp), ktm, dk, dp))
        rhsv = [sr[m], ur_dd, sz[m], uz_dd, dpi]
        for d in range(DIM):
            coef[m + 1][d] = t_scale(rhsv[d], acb(1) / (m + 1))
    return coef


def integrate(kind, y, ktm, ptm, kmax, pmax, dk, dp):
    r = R0
    target = acb(1)
    while (target - r).real.lower() > arb('1e-30'):
        remain = target - r
        h = H if remain.real.lower() > H.real.upper() else remain
        rho = h * 2
        outer = h * 4
        if (r - outer).real.lower() <= arb('0.05'):
            outer = r / 2
            rho = (h.real.upper() + outer.real.lower()) / 2
        assert (r - outer).real.lower() > arb('0.02')
        assert outer.real.lower() > rho.real.upper()
        assert rho.real.lower() > h.real.upper()
        L = lipschitz(kind, (r - outer).real.lower(), (r + outer).real.upper(),
                      kmax, pmax)
        Y0 = arb(0)
        for tm in y:
            Y0 = Y0.max(tm.mag(dk, dp))
        M = Y0 * (L * outer.real.upper()).exp()
        coef = taylor_coeffs(kind, y, r, ktm, ptm, dk, dp)
        ratio_out = (rho / outer).real.upper()
        cdisk = ratio_out ** (TAYLOR_N + 1) / (1 - ratio_out)
        S = arb(0)
        for m in range(TAYLOR_N + 1):
            mm = arb(0)
            for d in range(DIM):
                mm = mm.max(coef[m][d].mag(dk, dp))
            S += mm * (rho.real.upper() ** m)
        # The crude disk bound can be enormous when the Lipschitz constant is
        # large. Each tightening step multiplies the excess by cdisk, so the
        # iteration count has to cover that gap.
        for _ in range(400):
            cand = S + M * cdisk
            if cand < M:
                M = cand
            else:
                break
        assert M.is_finite()
        ratio = (h / outer).real.upper()
        rem = (M * ratio ** (TAYLOR_N + 1) / (1 - ratio)).upper()
        out = []
        for d in range(DIM):
            s = TM.const(0)
            tp = acb(1)
            for m in range(TAYLOR_N + 1):
                s = t_add(s, t_scale(coef[m][d], tp))
                tp *= h
            out.append(s.inflate(rem))
        y = out
        r = r + h
    return y


def det_tm(cols, dk, dp):
    return t_sub(t_mul(cols[0][0], cols[1][1], dk, dp),
                 t_mul(cols[0][1], cols[1][0], dk, dp))


def polynomial_excludes_zero(det, dk, dp):
    stack = [(arb(0, arb(dk).upper()), arb(0, arb(dp).upper()), 0)]
    checked = 0
    while stack:
        kb, pb, depth = stack.pop()
        checked += 1
        s = acb(0)
        for (a, b), val in det.c.items():
            s += val * (kb ** a) * (pb ** b)
        if abs(s).lower() - det.rem > 0:
            continue
        if depth >= 12 or checked > 40000:
            return False
        if kb.rad() >= pb.rad():
            left, right = split_interval(kb)
            stack.append((left, pb, depth + 1))
            stack.append((right, pb, depth + 1))
        else:
            left, right = split_interval(pb)
            stack.append((kb, left, depth + 1))
            stack.append((kb, right, depth + 1))
    return True


def wall_column(kind, ktm, ptm, kmax, pmax, dk, dp):
    tail, dtail = majorant_tail(kind, kmax, pmax, '0.5')
    assert tail < arb('1e-18') and dtail < arb('1e-16')
    y = eval_series(R0, series_tm(kind, ktm, ptm, dk, dp))
    y = [tm.inflate(dtail if i in (1, 3) else tail) for i, tm in enumerate(y)]
    y1 = integrate(kind, y, ktm, ptm, kmax, pmax, dk, dp)
    return (y1[0], y1[2])


def exclude_box(k0, p0, dk, dp):
    dk_a = as_arb(dk)
    dp_a = as_arb(dp)
    k0_a = as_arb(k0)
    p0_a = as_arb(p0)
    kmax = (k0_a - dk_a).abs_upper().max((k0_a + dk_a).abs_upper())
    pmax = (p0_a - dp_a).abs_upper().max((p0_a + dp_a).abs_upper())
    ktm = TM({(0, 0): acb(k0_a), (1, 0): acb(1)})
    ptm = TM({(0, 0): acb(p0_a), (0, 1): acb(1)})
    cols = [
        wall_column('A', ktm, ptm, kmax, pmax, dk_a, dp_a),
        wall_column('B', ktm, ptm, kmax, pmax, dk_a, dp_a),
    ]
    det = det_tm(cols, dk_a, dp_a)
    return polynomial_excludes_zero(det, dk_a, dp_a)


def point_det_bound(k, p):
    dk = arb(0)
    dp = arb(0)
    ktm = TM.const(k)
    ptm = TM.const(p)
    kmax = abs(arb(k))
    pmax = abs(arb(p))
    cols = [
        wall_column('A', ktm, ptm, kmax, pmax, dk, dp),
        wall_column('B', ktm, ptm, kmax, pmax, dk, dp),
    ]
    det = det_tm(cols, dk, dp)
    c0 = det.c.get((0, 0), acb(0))
    return (abs(c0).lower() - det.rem).lower(), (abs(c0).upper() + det.rem).upper(), c0


def initial_rectangles():
    rects = []
    k_centers = [Fraction(2 * i + 1, 4) for i in range(26)]
    p_centers = [Fraction(1 + 2 * i) for i in range(75)]
    for kc in k_centers:
        for pc in p_centers:
            rects.append((kc, pc, Fraction(1, 4), Fraction(1)))
    return rects


def cover_one(rect):
    return exclude_box(*rect)


def cover(limit=None):
    pending = initial_rectangles()
    if limit is not None:
        pending = pending[:limit]
    checked = 0
    workers = min(4, os.cpu_count() or 1)
    while pending:
        batch = pending
        pending = []
        print('batch', len(batch), 'workers', workers, flush=True)
        with Pool(workers) as pool:
            for rect, ok in zip(batch, pool.imap(cover_one, batch, chunksize=1)):
                checked += 1
                kc, pc, dk, dp = rect
                print('box', checked, 'k', kc, 'p', pc, 'dk', dk, 'dp', dp,
                      'ok', ok, flush=True)
                if ok:
                    continue
                if dk < Fraction(1, 1000) and dp < Fraction(1, 1000):
                    raise AssertionError(('box failed', kc, pc, dk, dp))
                if dk >= dp:
                    half = dk / 2
                    pending.append((kc - half, pc, half, dp))
                    pending.append((kc + half, pc, half, dp))
                else:
                    half = dp / 2
                    pending.append((kc, pc - half, dk, half))
                    pending.append((kc, pc + half, dk, half))
        print('round checked', checked, 'pending', len(pending), flush=True)
    return checked


def spot_checks():
    low, high, c0 = point_det_bound(0, 0)
    print('D(0,0)', c0, 'low', low, 'high', high)
    assert low > arb('0.06') and high < arb('0.07')
    assert abs(c0 - acb('0.0625')).upper() + (high - low) < arb('1e-12')
    near = None
    for k, p in (('3.8', '180.6'), ('3.84', '180.7'), ('3.7', '180.6')):
        low, high, c0 = point_det_bound(k, p)
        print('near zero', k, p, 'low', low, 'high', high)
        if near is None or high < near:
            near = high
    assert near < arb('1e-3')
    for k in ('3.7', '3.8', '3.84'):
        low, high, c0 = point_det_bound(k, 150)
        print('p=150', k, 'low', low, 'high', high)
        assert low > arb('0.1')
    for k, p in (('3.8', '-150'), ('-3.8', '150'), ('-3.8', '-150')):
        low, high, c0 = point_det_bound(k, p)
        print('symmetry', k, p, 'low', low, 'high', high)
        assert low > arb('0.1')


def main():
    print('python', sys.version.split()[0], 'flint', __import__('flint').__version__)
    assert arb(KMAX) ** 2 > RSTAR
    spot_checks()
    limit = None
    if len(sys.argv) == 2:
        limit = int(sys.argv[1])
        assert limit > 0
    checked = cover(limit)
    print('excluded boxes', checked)
    if limit is None:
        print('axisymmetric energy quotient at least', RSTAR)
    else:
        print('finished partial cover', limit)


if __name__ == '__main__':
    main()
