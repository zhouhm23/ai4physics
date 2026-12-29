"""Compare the inductive Frobenius tail bounds with the remainders inserted by the certificates."""
from fractions import Fraction as F
from multiprocessing import Pool
from pathlib import Path
import sys
import time

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import axisym
import energy
import verify_tails as v
from flint import arb, ctx

if not __debug__:
    raise RuntimeError('run without -O')

ctx.prec = 128


def lower_fraction(x):
    lo = x.lower()
    mantissa, exponent = lo.man_exp()
    return F(int(mantissa)) * F(2) ** int(exponent)


def as_fraction(x):
    x = F(x)
    return arb(x.numerator) / x.denominator


def tasks():
    items = []
    for kc, pc, dk, dp in axisym.initial_rectangles():
        items.append(('axis', None, max(abs(kc - dk), abs(kc + dk)),
                      max(abs(pc - dp), abs(pc + dp))))
    for n, kc, pc, dk, dp in energy.initial_rectangles():
        items.append(('non', n, max(abs(kc - dk), abs(kc + dk)),
                      max(abs(pc - dp), abs(pc + dp))))
    for p in (F('81.52'), F(78)):
        items.append(('non', 1, F('1.07'), p))
    for k, p in ((F(0), F(0)), (F('3.8'), F('180.6')), (F('3.84'), F('180.7')),
                 (F('3.7'), F('180.6')), (F('3.7'), F(150)), (F('3.8'), F(150)),
                 (F('3.84'), F(150))):
        items.append(('axis', None, k, p))
    return items


def run(task):
    kind, n, K, P = task
    if kind == 'axis':
        failures = 0
        for label in ('A', 'B'):
            old = axisym.majorant_tail(label, as_fraction(K), as_fraction(P), '0.5')
            new = v.bound_axis(label, F(K), F(P))
            failures += sum(new[i] > lower_fraction(old[i]) for i in range(2))
        return failures
    old = energy.majorant_tail(n, as_fraction(K), as_fraction(P), '0.5')
    new = v.bound_nonaxis(n, F(K), F(P))
    return sum(new[i] > lower_fraction(old[i]) for i in range(2))


def main():
    items = tasks()
    start = time.time()
    bad = 0
    compared = 0
    with Pool(4) as pool:
        for index, failures in enumerate(pool.imap(run, items, chunksize=8), 1):
            compared += 2 if items[index - 1][0] == 'axis' else 1
            if failures:
                bad += 1
                print('mismatch', items[index - 1], failures, flush=True)
            if index % 500 == 0 or index == len(items):
                print('processed', index, 'of', len(items),
                      'seconds', round(time.time() - start, 1), flush=True)
    print('parameter cases', len(items), 'comparisons', compared,
          'mismatches', bad, 'seconds', round(time.time() - start, 1))
    assert bad == 0


if __name__ == '__main__':
    main()
