"""Directed ball checks for the all-mode exterior inverse and Newton test."""
from flint import arb as B, ctx
from band_exterior import check

ctx.prec = 160


def constants():
    pi = B.pi()
    delta = B(1)/8
    v = (pi*(B(297)/70 + B(16)/256 - 1)).sqrt()
    dv = (pi*234/5).sqrt() + (pi*36/5).sqrt() + delta*(pi*67/35).sqrt()
    g = dv + 51*v
    check(g < 185)
    # Mean, first and second column, reaction, and high spatial frequencies
    a = (48*(delta*50)**(B(1)/3))**B('.75')/(2*pi)**B('1.5')
    b = (2*pi/(2-B(20)/13))**B('.65')*delta**B('.3')/(2*pi)**B('1.3')
    col = 50*(84*B('.02')*B(50)**(B(1)/7)+7*pi/3*B(50)**(-B(6)/7))**B('.35')/(2*pi)**B('.7')
    m = 6 + 5*col + 185*a + 50/(B(2).sqrt()*delta).sqrt()
    vertical = 3 + 185*b + 50/delta**B('.7')
    check(m < 580 and vertical < 280)
    # Rotated nonzero harmonics
    rot = (1+B('.01')**2).sqrt()
    grad = 100*rot
    half = 200*rot
    fourth = (2*pi)**B('.25')*(grad*half).sqrt()
    check(grad < 101 and half < 201 and fourth < 230)
    check((50**2+grad**2).sqrt() < 113)
    check(m+fourth < 810 and vertical+230 < 510)
    check(810**2+2*201 < 657000)
    print("Reaction, mean L4, mean vertical L20/7, oscillatory L4")
    print(g,m,vertical,fourth)


def certify(residual, defect, op_norm, radius, frequency, moment, probe):
    """Inputs are rigorous upper bounds except moment (lower), frequency (ball).
    probe bounds the space L2 norm of a first-mode test.
    """
    y, z, p, r, w, amp, test = map(B, (residual, defect, op_norm, radius,
                                       frequency, moment, probe))
    check(min(y.lower(),z.lower(),test.lower()) >= 0)
    check(p > 0 and r > 0 and w >= B('.5'))
    quadratic = 657000*p*p
    check(y+z*r+quadratic*r*r < r)
    check(z+2*quadratic*r < 1)
    check(amp > 201*p*r*test and w > p*r)
    return (w+B(0,(p*r).upper()))/B.pi()


if __name__ == "__main__":
    constants()
    trial = ("1e-19", ".2", "1000", "1e-14", ".51", ".01", "2")
    certify(*trial)
    for i,bad in enumerate(["1e-12","1","1e8","1e-6",".49","0","1e9"]):
        args = list(trial)
        args[i] = bad
        try:
            certify(*args)
        except ArithmeticError:
            continue
        raise AssertionError(i)
    print("Scalar self-tests only. No orbit data supplied.")
