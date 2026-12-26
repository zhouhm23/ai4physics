"""Starting vector on the outer strip with a fixed inner trace."""
from spline import log
from joined import Shell, np, sys, LinearOperator, gmres, splu


def initial(g,trace):
    u=g.xg
    t=np.r_[[u[0]]*3,u,[u[-1]]*3]
    z=((t[1:-3]+t[2:-2]+t[3:-1])/3)[2:]
    r=np.exp(z)-60
    v=trace[:,55:].copy()
    gauge=np.zeros(g.H+1,complex)
    gauge[1::2]=-v[1::2,-1]
    v+=gauge[:,None]
    out=np.exp(-.006*np.arange(g.H+1)[:,None,None]*r[None,:,None])*v[:,None,:]
    return np.column_stack((out.reshape(len(v),-1),gauge))


def solve(g,trace):
    a=initial(g,trace)
    size=a.shape[1]
    def pack(f):
        return np.r_[f[0].real,f[1:].copy().view(float).ravel()]
    def unpack(f):
        return np.vstack((f[:size],f[size:].view(complex).reshape(-1,size)))
    for i in range(10):
        data=np.column_stack((trace,a))
        res=g.residual(data)[:,110:]
        log(i,"res",np.linalg.norm(res))
        if np.linalg.norm(res)<1e-9:return a
        diag,blocks=g.matrices(data)
        lu=[splu(m[110:,110:].tocsc()) for m in diag]
        ops=[[(j,m[110:,110:]) for j,m in row] for row in blocks]
        def inv(b):
            return np.array([m.solve(r) for m,r in zip(lu,b)])
        def action(y):
            b=unpack(y)
            off=np.zeros_like(b)
            for n,row in enumerate(ops):
                for j,m in row:
                    off[n]+=m@(b[j] if j>=0 else b[-j].conj())
            return pack(b+inv(off))
        rhs=pack(-inv(res))
        A=LinearOperator((len(rhs),len(rhs)),matvec=action,dtype=float)
        hist=[]
        y,err=gmres(A,rhs,rtol=1e-7,restart=80,maxiter=3,callback=hist.append,callback_type="pr_norm")
        if err and hist[-1]>1e-3:raise ArithmeticError("GMRES")
        a+=unpack(y)
    raise ArithmeticError("Newton")


if __name__=="__main__":
    path,out=sys.argv[1:3]
    R=int(sys.argv[3])
    if R not in (120,240):raise ValueError("radius")
    g=Shell(path,28 if R==120 else 56,R,3)
    with np.load(path) as f:
        trace=f["a"][:4,-111:-1]
        shift=trace[1::2,-1].copy()
    a=solve(g,trace)
    a[1::2,-1]+=shift
    np.savez(out,a=a,x=g.xg,t=g.tg,w=g.w,speed=g.speed)
