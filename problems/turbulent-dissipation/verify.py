"""Rational certificates for the high-Re coefficients and support estimates."""
from fractions import Fraction as Q

def check(ok):
    if not ok:
        raise ArithmeticError("certificate failed")

def square_bounds(rad, lo, hi):
    check(0 < Q(lo)**2 < rad < Q(hi)**2)

class Poly(dict):
    """Sparse polynomials in x, y, z with rational coefficients."""

    def __init__(self, value=0):
        if isinstance(value, dict):
            super().__init__({k: Q(a) for k, a in value.items() if a})
        else:
            super().__init__({(0, 0, 0): Q(value)} if value else {})

    def __add__(self, other):
        other = as_poly(other)
        out = dict(self)
        for key, coeff in other.items():
            out[key] = out.get(key, 0) + coeff
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({key: -coeff for key, coeff in self.items()})

    def __sub__(self, other):
        return self + (-as_poly(other))

    def __rsub__(self, other):
        return as_poly(other) + (-self)

    def __mul__(self, other):
        other = as_poly(other)
        out = {}
        for left, a in self.items():
            for right, b in other.items():
                key = tuple(i + j for i, j in zip(left, right))
                out[key] = out.get(key, 0) + a * b
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        out = Poly(1)
        for _ in range(n):
            out = out * self
        return out

def as_poly(value):
    return value if isinstance(value, Poly) else Poly(value)

square_bounds(6, '2.4494897', '2.4494898')
square_bounds(Q(8, 81), '.3142696', '.3142697')
square_bounds(Q(2, 3), '.8164965', '.8164966')
square_bounds(Q(1, 3), '.5773502', '.5773503')
square_bounds(Q(1, 54), '.1360827', '.1360828')
print("平方根区间已核对")

# Pointwise identity in the variables c and u.
c = Poly({(1, 0, 0): 1})
u = Poly({(0, 1, 0): 1})
point = (Q(25, 8) * c * c + 50 * u * u - 2 * (c + 3 * u) ** 2
         - Q(9, 8) * (c - Q(16, 3) * u) ** 2)
check(point == Poly())
print("逐点恒等式已核对")

# Cleared numerator of 3V-S.
x = Poly({(1, 0, 0): 1})
y = Poly({(0, 1, 0): 1})
z = Poly({(0, 0, 1): 1})
coords = [x, y, z]
cleared = Poly()
for i in range(3):
    j, l = (i + 1) % 3, (i + 2) % 3
    cleared += ((coords[j] + coords[l] - coords[i]) * (coords[j] - coords[l]) ** 2
                * (coords[i] + coords[j]) * (coords[i] + coords[l]))
target = 2 * (x * y * (x + y) * (x - y) ** 2
              + y * z * (y + z) * (y - z) ** 2
              + z * x * (z + x) * (z - x) ** 2)
check(cleared - target == Poly())
print("汇总恒等式已核对")

e = Q(1, 25)
b = 1 - e
C = Q(1, 8)
check(2 * e == Q(2, 25))
margin = b * b - 3 * (2 * b * C + C * C)
check(margin == Q(154725, 1000000))
check(margin > 0)
print("二次型余量", margin)

# Linear perturbation of the cubic around a=1/sqrt(3).
Amin = b * Q('.8164965')
Lmax = e * (Q('.5773503') + Q('.1360828'))
upper = (b * Q('.3142697') + Lmax * Q('.8164966') / 3
         + Lmax ** 2 / (8 * Amin * Q('.5773502')))
check(upper < Q('.30970'))
check(1 + 9 * e ** 2 < Q('1.008') ** 2)
print("标量上界", upper)
print("黏性系数平方", 1 + 9 * e ** 2)

# New bound is smaller than 0.31193+1.002/R once R>2.691.
gap = Q('.31193') - Q('.30970')
check(gap == Q(223, 100000))
check(Q('2.691') > Q('0.006') / gap)
R = Q('2.691')
check(Q('.30970') + Q('1.008') / R < Q('.31193') + Q('1.002') / R)
print("ABC high-Re coefficient below", Q('.30970'))
print("upper bound in millionths, rounded out:", -((-upper * 10 ** 6) // 1))
