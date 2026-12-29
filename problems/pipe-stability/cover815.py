"""Exclude the non-axisymmetric shooting determinant for 81 <= p <= 81.5.

The large-wavenumber estimates used with this cover are in weighted.md.
Each rectangle also checks the inductive Frobenius tail. Run without -O.
"""
from fractions import Fraction as F
from multiprocessing import Pool
from pathlib import Path
import sys
import time

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import energy
import verify_tails as v
import verify_weighted
from flint import arb

if not __debug__:
    raise RuntimeError('run without -O')


def af(x):
    x = F(x)
    return arb(x.numerator) / x.denominator


def lower(x):
    mantissa, exponent = x.lower().man_exp()
    return F(int(mantissa)) * F(2) ** int(exponent)


def work(rect):
    n, kc, pc, dk, dp = rect
    K = abs(kc) + dk
    P = abs(pc) + dp
    old = energy.majorant_tail(
        n,
        af(kc - dk).abs_upper().max(af(kc + dk).abs_upper()),
        af(pc - dp).abs_upper().max(af(pc + dp).abs_upper()),
        '0.5',
    )
    new = v.bound_nonaxis(n, K, P)
    tails = all(new[i] <= lower(old[i]) for i in range(2))
    ok = energy.exclude_box(*rect)
    return rect, ok, tails


def covers(leaves, n, k0, k1, p0, p1):
    rects = [(kc - dk, kc + dk, pc - dp, pc + dp)
             for m, kc, pc, dk, dp in leaves if m == n]
    assert rects
    ks = sorted({k0, k1} | {x for a, b, c, d in rects for x in (a, b)})
    ps = sorted({p0, p1} | {x for a, b, c, d in rects for x in (c, d)})
    assert ks[0] == k0 and ks[-1] == k1 and ps[0] == p0 and ps[-1] == p1
    for a, b in zip(ks, ks[1:]):
        for c, d in zip(ps, ps[1:]):
            k, p = (a + b) / 2, (c + d) / 2
            count = sum(x <= k <= y and u <= p <= z for x, y, u, z in rects)
            assert count >= 1, (n, k, p, count)


if __name__ == '__main__':
    start = time.time()
    verify_weighted.main()
    assert F(89) ** 2 < 81 * 99
    assert 2 * 81 < 243
    assert 81 ** 2 + 1 <= 82 ** 2
    pending = [(n, F(2 * i + 1, 4), F(325, 4), F(1, 4), F(1, 4))
               for n in range(1, 9) for i in range(18)]
    assert len(pending) == 144
    leaves = []
    checked = 0
    with Pool(4) as pool:
        while pending:
            nxt = []
            for rect, ok, tails in pool.imap(work, pending, chunksize=1):
                checked += 1
                print('box', checked, *rect, 'ok', ok, 'rigorous_tail', tails, flush=True)
                if not tails:
                    raise AssertionError(('tail comparison failed', rect))
                if ok:
                    leaves.append(rect)
                else:
                    n, kc, pc, dk, dp = rect
                    if dk < F(1, 2000) or dp < F(1, 2000):
                        raise AssertionError(('box failed', rect))
                    if dk / F(1, 4) >= dp:
                        half = dk / 2
                        nxt += [(n, kc - half, pc, half, dp), (n, kc + half, pc, half, dp)]
                    else:
                        half = dp / 2
                        nxt += [(n, kc, pc - half, dk, half), (n, kc, pc + half, dk, half)]
            pending = nxt
    for n in range(1, 9):
        area = sum(4 * dk * dp for m, kc, pc, dk, dp in leaves if m == n)
        assert area == F(9, 2)
        covers(leaves, n, F(0), F(9), F(81), F(163, 2))
    print('excluded leaves', len(leaves), 'checked', checked,
          'seconds', round(time.time() - start, 2))
    print('non-axisymmetric energy quotient at least 81.5')
