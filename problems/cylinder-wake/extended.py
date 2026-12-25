"""Keep the complete r<=24 knot vector when extending the annulus."""
from matching import Matched, np, sys, log
from spline import Weak, BSpline
from probe_export import samples


class Extended(Matched):
    @staticmethod
    def radial_grid(N,R,stretch,nested=False):
        if (N,R,stretch,nested)!=(92,36,8,False):
            raise ValueError("expected the 72+20 grid")
        left=Weak.radial_grid(72,24,8)
        u=np.linspace(np.log(24),np.log(36),21)
        f=lambda x:x+.08*np.expm1(x)
        y=np.linspace(f(u[0]),f(u[-1]),21)
        for _ in range(8):
            u-=(f(u)-y)/(1+.08*np.exp(u))
        return np.r_[left,u[1:]]


def transfer(x,y):
    def knot(z):
        return np.r_[[z[0]]*3,z,[z[-1]]*3]
    t=knot(y)
    r=(t[1:-3]+t[2:-2]+t[3:-1])/3
    r=np.clip(r[2:],x[0],x[-1])
    def eval_at(z):
        return BSpline(knot(z),np.eye(len(z)+2),3)(r)[:,2:]
    return np.linalg.solve(eval_at(y),eval_at(x))


def archive(g,a,path):
    jets=[]
    for n,f in enumerate(a):
        z=np.zeros((95,43),complex)
        z[2:,1:-1]=f[:-1].reshape(93,41)
        if n%2:
            z[:,0]=z[:,1]
            z[:,-1]=z[:,-2]
        y=np.array([[X@z@T.T for T in samples(g.tg)] for X in samples(g.xg)])
        y[:,n%2,:,0]=0
        jets.append(y.real)
        if n:jets.append(y.imag)
    np.savez_compressed(path,x=g.xg[16:69],t=g.tg[:15],
                        jets=np.array(jets)[:,:,:,16:69,:15])


if __name__=="__main__":
    with np.load(sys.argv[1]) as data:
        if tuple(data["params"])!=(72,40,36,6,4,8):raise ValueError()
        old=data["a"]
        w=data["w"].item()
    g=Extended(92,40,36,6,4,8)
    g.activate()
    a=np.empty((7,g.size),complex)
    a[:,-1]=old[:,-1]
    a[:,:-1]=(transfer(Weak.radial_grid(72,36,8),g.xg)@
                old[:,:-1].reshape(7,73,41)).reshape(7,-1)
    w,a=g.solve(w,a)
    print("Force",a[0,-1],abs(a[1,-1]))
    np.savez(sys.argv[2],x=g.xg,t=g.tg,w=w,a=a)
    archive(g,a,sys.argv[3])
