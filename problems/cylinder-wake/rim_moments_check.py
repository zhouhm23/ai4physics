"""Direct time convolution check and local archive for rim_moments.py."""
from rim_moments import np, sys, Inner, Grown, correction
from spline_check import signed, independent
from probe_export import samples


def audit(source,target):
    with np.load(source) as f:
        x,t,w,a=f["x"],f["t"],f["w"].item(),f["a"]
    R=round(np.exp(x[-1]))
    N=len(x)-1
    M=len(t)-1
    if M==40:
        cls=Inner if R==24 else Grown
        end=15
    elif M==54:
        from angular import Small, Large
        cls=Small if R==24 else Large
        end=29
    else:
        raise ValueError("angular grid")
    g=cls(N,M,R,6,4,8)
    if not (np.array_equal(x,g.xg) and np.array_equal(t,g.tg)):
        raise ValueError("grid")
    raw,_=independent(g,w,a[:,:-1])
    h,l=g.rim(a[:,:-1])[:2]
    u,v=l/R,-h/R
    c,s=np.cos(g.t),np.sin(g.t)
    u[0]-=c
    v[0]+=s
    beta=4*np.maximum(-c,0)
    wt=g.ew*R**2
    for n in range(7):
        X,T=g.edge[n%2][:2]
        def pair(i,j):
            return sum(signed(i,k)*signed(j,n-k) for k in range(n-6,7))
        xx,xy,yy=pair(u,u),pair(u,v),pair(v,v)
        dr,dt=correction(R,g.t,n,w)
        ar=dr*a[n,-1]
        at=dt*a[n,-1]+.02j*n*w*v[n]*np.clip(4*c-2,0,1)
        addition=np.zeros_like(ar)
        for k in range(1,25):
            C,S=np.cos(k*g.t),np.sin(k*g.t)
            if n%2:
                C,S=S,-C
            value=(1j*n*w*R/k*u[n]*C-(u[n]*s+v[n]*c)*S-xx*C-xy*S
                   +.02*(k+1)/R*(u[n]*C+v[n]*S)
                   +(k+1)/(k+1.5+1j*n*w*R)*((xx-yy)*C+2*xy*S))
            value-=(beta*u[n]+ar)*C+(beta*v[n]+at)*S
            addition+=C*(wt@value)/np.pi
        raw[n]+=T.T@(wt*(ar+addition))-X.T@(wt*at)
    g.activate()
    err=np.linalg.norm(raw[:7])
    full=np.linalg.norm(g.residual(w,a))
    print(R,w/np.pi,a[0,-1],abs(a[1,-1]),err,full)
    if not (err<1e-8 and full<1e-8):
        raise ArithmeticError("residual")
    jets=[]
    for n,f in enumerate(a):
        z=np.zeros((N+3,M+3),complex)
        z[2:,1:-1]=f[:-1].reshape(N+1,M+1)
        if n%2:
            z[:,0]=z[:,1]
            z[:,-1]=z[:,-2]
        y=np.array([[X@z@T.T for T in samples(t)] for X in samples(x)])
        y[:,n%2,:,0]=0
        jets.append(y.real)
        if n:jets.append(y.imag)
    np.savez_compressed(target,x=x[22:69],t=t[:end],jets=np.array(jets)[:,:,:,22:69,:end])


if __name__=="__main__":
    audit(*sys.argv[1:])
