"""Bisect angular cells covering the measured window."""
from rim_moments import Grown, Inner, np, BSpline, sys


class Bisect:
    @staticmethod
    def angular_grid(M):
        if M!=54:
            raise ValueError("expected 40+14 intervals")
        t=Inner.angular_grid(40)
        return np.sort(np.r_[t,(t[:14]+t[1:15])/2])


class Small(Bisect,Inner):
    pass


class Large(Bisect,Grown):
    pass


def refine(source,target):
    with np.load(source) as f:
        x,t,w,a=f['x'],f['t'],f['w'].item(),f['a']
    N=len(x)-1
    R=round(np.exp(x[-1]))
    g=(Small if R==24 else Large)(N,54,R,6,4,8)
    g.activate()
    b=BSpline(np.r_[[0]*3,t,[t[-1]]*3],np.eye(43),3)
    for u in (t[:14]+t[1:15])/2:
        b=b.insert_knot(u)
    if not (np.array_equal(b.t[3:-3],g.tg) and np.array_equal(x,g.xg)):
        raise ValueError("grid")
    init=np.empty((7,g.size),complex)
    init[:,-1]=a[:,-1]
    for n,f in enumerate(a):
        z=np.zeros((N+1,43),complex)
        z[:,1:-1]=f[:-1].reshape(N+1,41)
        if n%2:
            z[:,0]=z[:,1]
            z[:,-1]=z[:,-2]
        init[n,:-1]=(z@b.c.T)[:,1:-1].ravel()
    w,a=g.solve(w,init)
    print("force",a[0,-1],abs(a[1,-1]))
    np.savez(target,x=g.xg,t=g.tg,w=w,a=a)


if __name__=="__main__":
    refine(*sys.argv[1:])
