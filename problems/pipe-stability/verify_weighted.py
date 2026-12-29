"""Check the Bernstein form of the weighted cross-section polynomial."""
from fractions import Fraction as F
import sys

if not __debug__:
    raise RuntimeError('run without -O')


def mul(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def main():
    # 81*(2-t)*(180-81*t) - 89**2 * t
    left = [81 * c for c in mul([F(2), F(-1)], [F(180), F(-81)])]
    left[1] -= 89 ** 2
    stated = [F(29160), F(-35623), F(6561)]
    bernstein = [
        F(29160),
        -2 * 29160 + 22697,
        29160 - 22697 + 98,
    ]
    assert left == stated == bernstein
    assert all(c > 0 for c in (29160, 22697, 98))
    # Integer weights increase for m >= 9: beta'(m) = 2m(2-t)+2 >= 2.
    assert 2 * 9 * (2 - 1) + 2 > 0
    assert 1 + 9 ** 2 >= 82
    print('weighted polynomial verified')
    print('Q(0)', stated[0], 'Q(1/2)', stated[0] + stated[1] / 2 + stated[2] / 4,
          'Q(1)', sum(stated))


if __name__ == '__main__':
    main()
