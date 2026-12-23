"""Validated energy-stability exclusion for non-axisymmetric pipe modes.

The script checks that the Euler--Lagrange shooting determinant does not
vanish for 1 <= n <= 8, |k| <= 9 and |p| <= 78.  Taylor models in the
parameters (k, p) are propagated by a Taylor method in r.  Run without -O.

Environment recorded by the accompanying note: Python 3.12.3, python-flint 0.9.0.
"""
from fractions import Fraction
from multiprocessing import Pool
from flint import acb, arb, ctx
import os
import sys

if not __debug__:
    raise RuntimeError('run without -O')

ctx.prec = 128

PORDER = 5
R0 = acb('0.5')
H = acb('0.04')
TAYLOR_N = 28
JSER = 32
RSTAR = 78
KMAX = 9
NMAX = 8


class TM:
    __slots__ = ('c', 'rem')

    def __init__(self, c=None, rem=0):
        self.c = {} if c is None else dict(c)
        self.rem = arb(rem)

    @staticmethod
    def const(z):
        z = z if isinstance(z, acb) else acb(z)
        return TM({(0, 0): z}, 0)

    def mag(self, dk, dp):
        s = self.rem
        for (a, b), val in self.c.items():
            s += abs(val).upper() * (dk ** a) * (dp ** b)
        return s.upper()

    def inflate(self, rad):
        return TM(self.c, self.rem + arb(rad))


def t_add(x, y):
    c = dict(x.c)
    for key, val in y.c.items():
        c[key] = c.get(key, acb(0)) + val
    return TM(c, x.rem + y.rem)


def t_neg(x):
    return TM({key: -val for key, val in x.c.items()}, x.rem)


def t_sub(x, y):
    return t_add(x, t_neg(y))


def t_scale(x, z):
    z = z if isinstance(z, acb) else acb(z)
    az = abs(z).upper()
    return TM({key: val * z for key, val in x.c.items()}, x.rem * az)


def t_mul(x, y, dk, dp):
    c = {}
    trunc = arb(0)
    for (a1, b1), v1 in x.c.items():
        for (a2, b2), v2 in y.c.items():
            a, b = a1 + a2, b1 + b2
            prod = v1 * v2
            if a + b <= PORDER:
                c[(a, b)] = c.get((a, b), acb(0)) + prod
            else:
                trunc += abs(prod).upper() * (dk ** a) * (dp ** b)
    px = arb(0)
    py = arb(0)
    for (a, b), val in x.c.items():
        px += abs(val).upper() * (dk ** a) * (dp ** b)
    for (a, b), val in y.c.items():
        py += abs(val).upper() * (dk ** a) * (dp ** b)
    rem = px * y.rem + py * x.rem + x.rem * y.rem + trunc
    extra = arb(0)
    mid = {}
    for key, val in c.items():
        mid[key] = acb(val.real.mid(), val.imag.mid())
        extra += (val.real.rad() + val.imag.rad()) * (dk ** key[0]) * (dp ** key[1])
    return TM(mid, rem + extra)


def series_tm(n, ktm, ptm, amps, dk, dp):
    """Frobenius coefficients through JSER+1, as Taylor models."""
    J = JSER
    U = [TM.const(0) for _ in range(J + 2)]
    V = [TM.const(0) for _ in range(J + 2)]
    W = [TM.const(0) for _ in range(J + 2)]
    P = [TM.const(0) for _ in range(J + 2)]
    U[0] = TM.const(amps[0])
    W[0] = TM.const(amps[1])
    P[0] = TM.const(amps[2])
    V[0] = t_scale(U[0], acb(1j))
    I = acb(1j)
    k2 = t_mul(ktm, ktm, dk, dp)
    for j in range(1, J + 2):
        if j == 1:
            num = t_add(t_sub(t_scale(t_mul(P[0], ktm, dk, dp), I),
                              t_mul(ptm, U[0], dk, dp)),
                        t_mul(k2, W[0], dk, dp))
            W[1] = t_scale(num, 1 / acb(4 * (n + 1)))
            alpha = (n + 1) ** 2 - n * n - 1
            coef = acb(alpha) * I * (n + 2) / n + 2 * I * n
            rhs = t_add(t_add(t_scale(P[0], I * n), t_mul(k2, V[0], dk, dp)),
                        t_scale(t_mul(ktm, W[0], dk, dp), acb(alpha) / n))
            U[1] = t_scale(rhs, 1 / coef)
            V[1] = t_add(t_scale(t_mul(ktm, W[0], dk, dp), acb(1) / (-n)),
                         t_scale(U[1], I * (n + 2) / n))
        else:
            alpha = (n - 1 + 2 * j) ** 2 - n * n - 1
            aU = acb(alpha) * I * (n + 2 * j) / n + 2 * I * n
            bU = acb(alpha + 2 * (n + 2 * j))
            rhs_t = t_add(t_mul(k2, V[j - 1], dk, dp),
                          t_scale(t_mul(ktm, W[j - 1], dk, dp), acb(alpha) / n))
            rhs_r = t_sub(t_sub(t_mul(k2, U[j - 1], dk, dp),
                                t_mul(ptm, W[j - 2], dk, dp)),
                          t_scale(t_mul(ktm, W[j - 1], dk, dp), 2 * I))
            A11, A12 = aU, -I * n
            A21, A22 = bU, acb(-(n + 2 * j - 2))
            det = A11 * A22 - A12 * A21
            U[j] = t_scale(t_sub(t_scale(rhs_t, A22), t_scale(rhs_r, A12)), 1 / det)
            P[j - 1] = t_scale(t_sub(t_scale(rhs_r, A11), t_scale(rhs_t, A21)), 1 / det)
            V[j] = t_add(t_scale(t_mul(ktm, W[j - 1], dk, dp), acb(1) / (-n)),
                         t_scale(U[j], I * (n + 2 * j) / n))
            num = t_add(t_sub(t_scale(t_mul(P[j - 1], ktm, dk, dp), I),
                              t_mul(ptm, U[j - 1], dk, dp)),
                        t_mul(k2, W[j - 1], dk, dp))
            W[j] = t_scale(num, 1 / acb(4 * j * (n + j)))
    return U, V, W, P


def eval_series(n, r, coeffs):
    U, V, W, P = coeffs
    ur = TM.const(0)
    dur = TM.const(0)
    uth = TM.const(0)
    duth = TM.const(0)
    uz = TM.const(0)
    duz = TM.const(0)
    pi = TM.const(0)
    for j in range(JSER + 1):
        pu = n - 1 + 2 * j
        rp = r ** pu
        ur = t_add(ur, t_scale(U[j], rp))
        uth = t_add(uth, t_scale(V[j], rp))
        if pu >= 1:
            dur = t_add(dur, t_scale(U[j], pu * r ** (pu - 1)))
            duth = t_add(duth, t_scale(V[j], pu * r ** (pu - 1)))
        pz = n + 2 * j
        uz = t_add(uz, t_scale(W[j], r ** pz))
        duz = t_add(duz, t_scale(W[j], pz * r ** (pz - 1)))
        pi = t_add(pi, t_scale(P[j], r ** pz))
    return [ur, dur, uth, duth, uz, duz, pi]


def majorant_tail(n, kmax, pmax, r):
    """Uniform bound on the omitted Frobenius tail for |k|<=kmax, |p|<=pmax."""
    kmax = arb(kmax)
    pmax = arb(pmax)
    rr = arb(r)
    JMAX = JSER + 24
    MU = [arb(0) for _ in range(JMAX + 1)]
    MV = [arb(0) for _ in range(JMAX + 1)]
    MW = [arb(0) for _ in range(JMAX + 1)]
    MP = [arb(0) for _ in range(JMAX + 1)]
    MU[0] = MV[0] = MW[0] = MP[0] = arb(1)
    # j = 1.  The coefficient of U[1] equals 4 i (n+1).
    MW[1] = (kmax * MP[0] + pmax * MU[0] + kmax * kmax * MW[0]) / (4 * (n + 1))
    alpha = arb(2 * n)
    rhs = arb(n) * MP[0] + kmax * kmax * MV[0] + (alpha / n) * kmax * MW[0]
    MU[1] = rhs / (4 * (n + 1))
    MV[1] = (kmax / n) * MW[0] + arb(n + 2) / n * MU[1]
    for j in range(2, JMAX + 1):
        alpha = arb(2 * (2 * j * j + 2 * j * n - 2 * j - n))
        # alpha above is (n-1+2j)^2 - n^2 - 1
        assert alpha == arb((n - 1 + 2 * j) ** 2 - n * n - 1)
        A11 = alpha * (n + 2 * j) / n + 2 * n
        A12 = arb(n)
        A21 = alpha + 2 * (n + 2 * j)
        A22 = arb(n + 2 * j - 2)
        det = A11 * A22 - A12 * A21
        det_exact = arb(16 * j * (j - 1) * (j + n) * (j + n - 1)) / n
        assert abs(det - det_exact) < arb('1e-20')
        rhs_t = kmax * kmax * MV[j - 1] + alpha * (kmax / n) * MW[j - 1]
        rhs_r = kmax * kmax * MU[j - 1] + pmax * MW[j - 2] + 2 * kmax * MW[j - 1]
        MU[j] = (rhs_t * A22 + A12 * rhs_r) / det
        MP[j - 1] = (A11 * rhs_r + rhs_t * A21) / det
        MV[j] = (kmax / n) * MW[j - 1] + arb(n + 2 * j) / n * MU[j]
        MW[j] = (kmax * MP[j - 1] + pmax * MU[j - 1] + kmax * kmax * MW[j - 1]) / (4 * j * (n + j))
    tail = arb(0)
    dtail = arb(0)
    for j in range(JSER + 1, JMAX + 1):
        pu = n - 1 + 2 * j
        pz = n + 2 * j
        tail += (MU[j] + MV[j]) * rr ** pu + (MW[j] + MP[j]) * rr ** pz
        if pu >= 1:
            dtail += (MU[j] + MV[j]) * pu * rr ** (pu - 1)
        dtail += MW[j] * pz * rr ** (pz - 1)
    ratio = arb(0)
    for seq in (MU, MV, MW, MP):
        if seq[JMAX - 1] > 0:
            ratio = ratio.max(seq[JMAX] / seq[JMAX - 1])
    step = rr * rr * ratio
    assert step < arb('0.5')
    geom = step / (1 - step)
    last = (MU[JMAX] + MV[JMAX] + MW[JMAX] + MP[JMAX]) * rr ** (n - 1 + 2 * JMAX)
    tail = tail + (tail + last) * geom
    dtail = dtail + (dtail + arb(4 * (JMAX + 2)) * last / rr) * geom
    return tail.upper(), dtail.upper()


def lipschitz(rmin, rmax, n, kmax, pmax):
    """Infinity-norm growth bound for the first-order system."""
    rmin = arb(rmin)
    rmax = arb(rmax)
    n = arb(n)
    kmax = arb(kmax)
    pmax = arb(pmax)
    ur_dd = 1 / rmin + 1 / rmin ** 2 + n / rmin + n / rmin ** 2 + kmax
    uth_dd = n / rmin + 1 / rmin + (n * n + 1) / rmin ** 2 + kmax ** 2 + 2 * n / rmin ** 2
    uz_dd = kmax + pmax * rmax + 1 / rmin + n * n / rmin ** 2 + kmax ** 2
    dpi = (ur_dd + 1 / rmin + (n * n + 1) / rmin ** 2 + kmax ** 2
           + 2 * n / rmin ** 2 + pmax * rmax)
    return ur_dd.max(uth_dd).max(uz_dd).max(dpi).max(arb(1)).upper()


def taylor_coeffs(y, r, n, ktm, ptm, dk, dp):
    dim = 7
    coef = [[TM.const(0) for _ in range(dim)] for _ in range(TAYLOR_N + 1)]
    for d in range(dim):
        coef[0][d] = y[d]
    inv = [acb((-1) ** m) / r ** (m + 1) for m in range(TAYLOR_N + 1)]
    inv2 = [acb((m + 1) * (-1) ** m) / r ** (m + 2) for m in range(TAYLOR_N + 1)]

    def conv_scalar(tms, scalars, m):
        s = TM.const(0)
        for j in range(m + 1):
            s = t_add(s, t_scale(tms[j], scalars[m - j]))
        return s

    for m in range(TAYLOR_N):
        ur = [coef[j][0] for j in range(m + 1)]
        sr = [coef[j][1] for j in range(m + 1)]
        uth = [coef[j][2] for j in range(m + 1)]
        st = [coef[j][3] for j in range(m + 1)]
        uz = [coef[j][4] for j in range(m + 1)]
        sz = [coef[j][5] for j in range(m + 1)]
        pi = [coef[j][6] for j in range(m + 1)]
        I = acb(1j)
        k2 = t_mul(ktm, ktm, dk, dp)
        ur_dd = t_add(t_add(t_add(t_add(
            t_scale(conv_scalar(sr, inv, m), -1),
            conv_scalar(ur, inv2, m)),
            t_scale(conv_scalar(st, inv, m), -I * n)),
            t_scale(conv_scalar(uth, inv2, m), I * n)),
            t_neg(t_mul(sz[m], t_scale(ktm, I), dk, dp)))
        lap = t_sub(t_sub(t_sub(t_add(ur_dd, conv_scalar(sr, inv, m)),
                                t_scale(conv_scalar(ur, inv2, m), n * n + 1)),
                          t_mul(ur[m], k2, dk, dp)),
                    t_scale(conv_scalar(uth, inv2, m), 2 * I * n))
        uth_dd = t_add(t_add(t_add(t_add(
            t_scale(conv_scalar(pi, inv, m), I * n),
            t_scale(conv_scalar(st, inv, m), -1)),
            t_scale(conv_scalar(uth, inv2, m), n * n + 1)),
            t_mul(uth[m], k2, dk, dp)),
            t_scale(conv_scalar(ur, inv2, m), -2 * I * n))
        rur = t_scale(ur[m], r)
        ruz = t_scale(uz[m], r)
        if m:
            rur = t_add(rur, ur[m - 1])
            ruz = t_add(ruz, uz[m - 1])
        uz_dd = t_add(t_add(t_sub(t_sub(
            t_mul(pi[m], t_scale(ktm, I), dk, dp),
            t_mul(rur, ptm, dk, dp)),
            conv_scalar(sz, inv, m)),
            t_scale(conv_scalar(uz, inv2, m), n * n)),
            t_mul(uz[m], k2, dk, dp))
        dpi = t_add(lap, t_mul(ruz, ptm, dk, dp))
        rhsv = [sr[m], ur_dd, st[m], uth_dd, sz[m], uz_dd, dpi]
        for d in range(dim):
            coef[m + 1][d] = t_scale(rhsv[d], acb(1) / (m + 1))
    return coef


def integrate(y, n, ktm, ptm, kmax, pmax, dk, dp):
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
        L = lipschitz((r - outer).real.lower(), (r + outer).real.upper(), n, kmax, pmax)
        Y0 = arb(0)
        for tm in y:
            Y0 = Y0.max(tm.mag(dk, dp))
        # Crude disk bound, then tightened by the Taylor polynomial.
        M = Y0 * (L * outer.real.upper()).exp()
        coef = taylor_coeffs(y, r, n, ktm, ptm, dk, dp)
        ratio_out = (rho / outer).real.upper()
        cdisk = ratio_out ** (TAYLOR_N + 1) / (1 - ratio_out)
        S = arb(0)
        for m in range(TAYLOR_N + 1):
            mm = arb(0)
            for d in range(7):
                mm = mm.max(coef[m][d].mag(dk, dp))
            S += mm * (rho.real.upper() ** m)
        for _ in range(60):
            cand = S + M * cdisk
            if cand < M:
                M = cand
            else:
                break
        ratio = (h / outer).real.upper()
        rem = (M * ratio ** (TAYLOR_N + 1) / (1 - ratio)).upper()
        out = []
        for d in range(7):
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
    def entry(i, j):
        return cols[j][i]
    t1 = t_mul(entry(1, 1), entry(2, 2), dk, dp)
    t2 = t_mul(entry(1, 2), entry(2, 1), dk, dp)
    t3 = t_mul(entry(1, 0), entry(2, 2), dk, dp)
    t4 = t_mul(entry(1, 2), entry(2, 0), dk, dp)
    t5 = t_mul(entry(1, 0), entry(2, 1), dk, dp)
    t6 = t_mul(entry(1, 1), entry(2, 0), dk, dp)
    return t_add(t_sub(t_mul(entry(0, 0), t_sub(t1, t2), dk, dp),
                       t_mul(entry(0, 1), t_sub(t3, t4), dk, dp)),
                 t_mul(entry(0, 2), t_sub(t5, t6), dk, dp))


def split_interval(x):
    lo = x.lower()
    hi = x.upper()
    mid = (lo + hi) / 2
    return arb(lo).union(arb(mid)), arb(mid).union(arb(hi))


def polynomial_excludes_zero(det, dk, dp):
    """True if the Taylor model of det stays away from zero on the box."""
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


def as_arb(x):
    if isinstance(x, Fraction):
        return arb(x.numerator) / x.denominator
    return arb(x)


def exclude_box(n, k0, p0, dk, dp):
    """Return True if the shooting determinant misses zero on the box."""
    dk = as_arb(dk)
    dp = as_arb(dp)
    k0 = as_arb(k0)
    p0 = as_arb(p0)
    kmax = (k0 - dk).abs_upper().max((k0 + dk).abs_upper())
    pmax = (p0 - dp).abs_upper().max((p0 + dp).abs_upper())
    tail, dtail = majorant_tail(n, kmax, pmax, '0.5')
    assert tail < arb('1e-18') and dtail < arb('1e-16')
    ktm = TM({(0, 0): acb(k0), (1, 0): acb(1)})
    ptm = TM({(0, 0): acb(p0), (0, 1): acb(1)})
    cols = []
    for amps in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        y = eval_series(n, R0, series_tm(n, ktm, ptm, amps, dk, dp))
        y = [tm.inflate(dtail if i in (1, 3, 5) else tail) for i, tm in enumerate(y)]
        y1 = integrate(y, n, ktm, ptm, kmax, pmax, dk, dp)
        cols.append((y1[0], y1[2], y1[4]))
    det = det_tm(cols, dk, dp)
    return polynomial_excludes_zero(det, dk, dp)


def point_det_bound(n, k, p):
    """Validated enclosure of |det| at one parameter point, returned as a lower bound."""
    dk = arb(0)
    dp = arb(0)
    tail, dtail = majorant_tail(n, abs(arb(k)), abs(arb(p)), '0.5')
    ktm = TM.const(k)
    ptm = TM.const(p)
    cols = []
    for amps in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        y = eval_series(n, R0, series_tm(n, ktm, ptm, amps, dk, dp))
        y = [tm.inflate(dtail if i in (1, 3, 5) else tail) for i, tm in enumerate(y)]
        y1 = integrate(y, n, ktm, ptm, abs(arb(k)), abs(arb(p)), dk, dp)
        cols.append((y1[0], y1[2], y1[4]))
    det = det_tm(cols, dk, dp)
    c0 = det.c.get((0, 0), acb(0))
    return (abs(c0).lower() - det.rem).lower(), (abs(c0).upper() + det.rem).upper()


def initial_rectangles():
    rects = []
    # Half-widths 1/4 and 1 cover [0, 9] x [0, 78].
    k_centers = [Fraction(2 * i + 1, 4) for i in range(18)]
    p_centers = [Fraction(1 + 2 * i) for i in range(39)]
    for n in range(1, NMAX + 1):
        for kc in k_centers:
            for pc in p_centers:
                rects.append((n, kc, pc, Fraction(1, 4), Fraction(1)))
    return rects


def cover_one(rect):
    n, kc, pc, dk, dp = rect
    ok = exclude_box(n, kc, pc, dk, dp)
    return ok


def cover(only_n=None):
    pending = initial_rectangles()
    if only_n is not None:
        pending = [rect for rect in pending if rect[0] == only_n]
    checked = 0
    workers = min(4, os.cpu_count() or 1)
    while pending:
        batch = pending
        pending = []
        print('batch', len(batch), 'workers', workers, flush=True)
        with Pool(workers) as pool:
            for rect, ok in zip(batch, pool.imap(cover_one, batch, chunksize=1)):
                checked += 1
                n, kc, pc, dk, dp = rect
                print(
                    'box', checked, 'n', n, 'k', kc, 'p', pc,
                    'dk', dk, 'dp', dp, 'ok', ok, flush=True,
                )
                if ok:
                    continue
                if dk < Fraction(1, 1000) and dp < Fraction(1, 1000):
                    raise AssertionError(('box failed', n, kc, pc, dk, dp))
                if dk >= dp:
                    half = dk / 2
                    pending.append((n, kc - half, pc, half, dp))
                    pending.append((n, kc + half, pc, half, dp))
                else:
                    half = dp / 2
                    pending.append((n, kc, pc - half, dk, half))
                    pending.append((n, kc, pc + half, dk, half))
        print('round checked', checked, 'pending', len(pending), flush=True)
    return checked


def main():
    print('python', sys.version.split()[0], 'flint', __import__('flint').__version__)
    # Analytic tails used by the note: |k|>=9 or n>=9 give energy quotient at least 81.
    assert arb(KMAX) ** 2 > RSTAR
    assert arb(NMAX + 1) ** 2 > RSTAR
    # The shooting matrix detects the known energy eigenvalue near p=81.52,
    # and stays away from zero at the same wave number and p=78.
    low, high = point_det_bound(1, '1.07', '81.52')
    print('near eigenvalue |det| upper', high)
    assert high < arb('1e-4')
    low78, high78 = point_det_bound(1, '1.07', '78')
    print('p=78 |det| lower', low78)
    assert low78 > arb('0.02')
    only_n = None
    if len(sys.argv) == 2:
        only_n = int(sys.argv[1])
        assert 1 <= only_n <= NMAX
    checked = cover(only_n)
    print('excluded boxes', checked)
    if only_n is None:
        print('energy quotient at least', RSTAR)
    else:
        print('finished azimuthal number', only_n)


if __name__ == '__main__':
    main()
