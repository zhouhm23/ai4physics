"""Integer interval certificate for the Blasius equation 2f''' + f f'' = 0."""


S = 10**260
M, T, N = 16, 23, 156  # step 1/M, endpoint, Taylor remainder order


def div(x, d):
    # Positive integer d. Python // rounds toward minus infinity.
    return x[0] // d, -((-x[1]) // d)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def jets(box, n):
    """Enclose normalized derivatives through order n at any state in box."""
    u, v, w = ([component] for component in box)
    for k in range(n):
        lo = hi = 0
        for j in range(k + 1):
            a, b = u[j]
            c, d = w[k-j]
            p = a*c, a*d, b*c, b*d
            lo += min(p)
            hi += max(p)
        u.append(div(v[k], k+1))
        v.append(div(w[k], k+1))
        w.append(div((-hi, -lo), 2*(k+1)*S))
    return u, v, w


def step(state, m, n):
    u, v, w = state
    vmax = v[1] + div(w, m)[1]
    umax = u[1] + div((0, vmax), m)[1]
    tube = (u[0], umax), (v[0], vmax), (0, w[1])
    result = []
    for poly, remainder in zip(jets(state, n-1), jets(tube, n)):
        value = remainder[n]
        for coefficient in reversed(poly):
            value = add(coefficient, div(value, m))
        result.append(value)
    return tuple(result)


def solve(m, t, n):
    state = (0, 0), (0, 0), (S, S)
    for _ in range(m*t):
        state = step(state, m, n)
    u, v, w = state
    if min(u[0], v[0], w[0]) <= 0:
        raise ArithmeticError(state)
    tail = div((0, 2*S*w[1]), u[0])[1]
    return state, tail, (v[0], v[1]+tail)


if __name__ == "__main__":
    state, tail, (a, b) = solve(M, T, N)
    D = 10**100
    q = 3320573362151962989371800620105829665470935614126798181004475640198724174018064405070490731855146368
    if not (0 < a <= b and q**2*b**3 < D**2*S**3 < (q+1)**2*a**3):
        raise ArithmeticError("Insufficient enclosure")
    if not 0 < tail < 7*S//10**110:
        raise ArithmeticError("Tail too wide")
    print(f"0.{q} < f''(0) < 0.{q+1}")
    print("Tail < 7e-110")
