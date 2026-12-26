"""Continue a joined solution one more doubling downstream."""
from joined import Joint, BSpline, sys, np


def grow(path,archive,target):
    with np.load(archive) as f:
        old,x,w=f["a"],f["shell"],f["w"].item()
    if len(x)!=57 or abs(np.exp(x[-1])-240)>1e-10:
        raise ValueError("expected the joined 240 solution")
    H=len(old)-1
    g=Joint(path,None,H)
    seed=np.zeros((H+1,g.size),complex)
    m=g.g.size
    seed[:,:m]=old[:,:m]
    seed[:,-1]=old[:,-1]
    def knot(z):
        return np.r_[[z[0]]*3,z,[z[-1]]*3]
    y=g.s.xg
    t=knot(y)
    z=((t[1:-3]+t[2:-2]+t[3:-1])/3)[2:]
    def mat(u):
        return BSpline(knot(u),np.eye(len(u)+2),3)(np.clip(z,u[0],u[-1]))
    U,V=mat(x),mat(y)
    for n,f in enumerate(old):
        a=f[:m].reshape(-1,55)
        psi=a[-1]+f[-1]
        der=3*(a[-1]-a[-2])/(g.g.xg[-1]-g.g.xg[-2])
        p=psi+(der+1j*n*.53*60*psi)*(x[1]-x[0])/3
        left=np.vstack((psi,p))
        test=U@np.vstack((left,f[m:-1].reshape(-1,55)))
        test*=np.exp(-.012*n*np.maximum(np.exp(z)-240,0))[:,None]
        seed[n,m:-1]=np.linalg.solve(V[:,2:],test-V[:,:2]@left).ravel()
    w,a=g.solve(w,seed)
    np.savez(target,x=g.g.xg,t=g.g.tg,w=w,a=a,shell=g.s.xg)


if __name__=="__main__":
    grow(*sys.argv[1:])
