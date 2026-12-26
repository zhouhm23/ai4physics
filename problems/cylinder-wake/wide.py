"""Fixed narrow-band linearization with full harmonic residual replay."""
from refined import Refined, np, sys
from spline import log, LinearOperator, gmres


def solve(g,w,a,target):
    anchor=a[1]/np.linalg.norm(a[1])
    def pack(b,d):
        return np.r_[b[0].real,b[1:].copy().view(float).ravel(),d]
    def unpack(y):
        return np.vstack((y[:g.size],y[g.size:-1].view(complex).reshape(-1,g.size))),y[-1]
    for it in range(10):
        f=g.residual(w,a)
        phase=np.vdot(anchor,a[1]).imag
        norm=np.linalg.norm(f)
        log(it,"St",w/np.pi,"res",norm,"phase",phase)
        if norm<1e-10 and abs(phase)<1e-10:
            np.savez(target,x=g.g.xg,t=g.g.tg,w=w,a=a,shell=g.s.xg)
            return
        if it==0:
            inv,apply=g.jac(w,a,core_band=6,shell_band=2)
            def mat(y):
                b,d=unpack(y)
                return pack(apply(b,d),np.vdot(anchor,b[1]).imag)
            log("factorized")
        rhs=pack(-inv(f),-phase)
        op=LinearOperator((len(rhs),)*2,matvec=mat,dtype=float)
        hist=[]
        y,err=gmres(op,rhs,rtol=1e-4,restart=100,maxiter=3,
                    callback=hist.append,callback_type="pr_norm")
        b,d=unpack(y)
        log("gmres",len(hist),hist[-1],np.linalg.norm(b),d)
        if err and hist[-1]>.01:raise ArithmeticError("GMRES")
        a=a+b
        w+=d
        np.savez(target+".step.npz",x=g.g.xg,t=g.g.tg,w=w,a=a,shell=g.s.xg)
    raise ArithmeticError("iteration")


def run(trace,original,seed,target,H):
    g=Refined(trace,original,H)
    with np.load(seed) as f:
        for key,z in zip(("x","t","shell"),(g.g.xg,g.g.tg,g.s.xg)):
            if not np.array_equal(f[key],z):raise ValueError("grid")
        coef=f["a"]
        a=np.zeros((H+1,g.size),complex)
        a[:len(coef)]=coef
        w=f["w"].item()
    solve(g,w,a,target)


if __name__=="__main__":
    run(*sys.argv[1:5],int(sys.argv[5]))
