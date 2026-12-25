"""Check both the frequency and the coefficient derivatives at all modes."""
from matching import Matched, np


def test():
    g=Matched(12,10,16,6,4,8)
    g.activate()
    rng=np.random.default_rng(170)
    def field(scale):
        a=scale*(rng.normal(size=(7,g.size))+1j*rng.normal(size=(7,g.size)))
        a[0]=a[0].real
        a[:,-1]*=100
        return a
    w=.517
    a,b=field(.004),field(.01)
    inv,jac=g.jac(w,a)
    eps=1e-5
    for v,freq in [(b,0),(0*b,1)]:
        approx=inv((g.residual(w+freq*eps,a+eps*v)-
                    g.residual(w-freq*eps,a-eps*v))/(2*eps))
        exact=jac(v,freq)
        err=np.linalg.norm(exact-approx)/np.linalg.norm(exact)
        print("relative Jacobian error",err)
        if not err<2e-7:
            raise ArithmeticError("linearization mismatch")


if __name__=="__main__":
    test()
