"""Joint momentum with radial bisection through the test window."""
from joined import Joint, Shell, Large, BSpline, np, sys


class Radial(Large):
    max_order=20

    @staticmethod
    def radial_grid(N,R,stretch,nested=False):
        if N!=178:raise ValueError("expected 132+46 layers")
        x=Large.radial_grid(132,R,stretch,nested)
        return np.sort(np.r_[x,(x[22:68]+x[23:69])/2])


class Refined(Joint):
    def __init__(self,path,archive,H=6):
        with np.load(archive) as f:
            x,t,outer,w,old=f["x"],f["t"],f["shell"],f["w"].item(),f["a"]
        N,R=len(outer)-1,round(np.exp(outer[-1]))
        self.H=H
        self.g=Radial(178,54,60,H,4,8)
        self.s=Shell(path,N,R,H)
        self.cut=self.g.size-110
        self.size=self.cut+self.s.size
        self.w=w
        a=np.zeros((H+1,self.size),complex)
        if len(x)!=133 or not np.array_equal(t,self.g.tg) or not np.array_equal(outer,self.s.xg):
            raise ValueError("seed")
        b=BSpline(np.r_[[0]*3,x,[x[-1]]*3],np.eye(135),3)
        for z in (x[22:68]+x[23:69])/2:
            b=b.insert_knot(z)
        if not np.array_equal(b.t[3:-3],self.g.xg):
            raise ValueError("knots")
        m=133*55
        for n,f in enumerate(old):
            a[n,:self.g.size]=(b.c[2:,2:]@f[:m].reshape(133,55)).ravel()
            a[n,self.g.size:]=f[m:]
        self.seed=a


if __name__=="__main__":
    g=Refined(sys.argv[1],sys.argv[2])
    w,a=g.solve(g.w,g.seed)
    np.savez(sys.argv[3],x=g.g.xg,t=g.g.tg,w=w,a=a,shell=g.s.xg)
