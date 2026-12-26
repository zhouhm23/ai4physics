"""Retained and omitted weak momentum on the local fine angular grid."""
from pair_bound import B, Z, I, np, acb_mat, arb_mat, square, check, jets, weights, nodes, table, modes


def tests(x,t,coeff):
    check(coeff.shape==(29,15) and abs(coeff).max()<.1)
    v=np.zeros((35,21),complex)
    v[3:32,3:18]=coeff
    for i in range(32):
        X=table(x,i)
        for j in range(18):
            T=table(t,j)
            a=acb_mat([[Z(float(u.real),float(u.imag)) for u in row]
                       for row in v[i:i+4,j:j+4]])
            def op(k,h):
                return X[k]*a*T[h].transpose()
            P,Q=op(1,0),op(0,1)
            ell=op(1,1)-Q
            m=op(0,2)+2*P-op(2,0)
            Y=op(2,1)+op(0,3)
            L=op(2,0)+op(0,2)
            W=op(3,0)+op(1,2)-2*L
            yield zip(*(a.entries() for a in (P,Q,ell,m,Y,W,L)))


def compute(archive,probes):
    with np.load(archive) as f:
        x,t=[list(map(B,map(float,f[key]))) for key in ("x","t")]
        y=f["jets"]
    check(len(x)==93 and len(t)==29 and t[0]==0 and t[-1]<1)
    check(x[0].exp()>3 and x[-1].exp()<23)
    check(y.shape==(17,2,2,93,29) and abs(y).max()<100)
    for k,v in enumerate(y):
        check(not v[:,((k+1)//2)%2,:,0].any())
    for grid in (x,t):
        check(all(B(".01")<r-l<B(".06") for l,r in zip(grid,grid[1:])))
    iters={n:tests(x,t,coeff) for n,coeff in probes.items()}
    mass={n:Z(0) for n in probes}
    force=mass.copy()
    dual={n:B(0) for n in probes}
    for i in range(32):
        dx=x[i+1]-x[i]
        A,D=jets(dx,0,1)
        rr=[(x[i]+dx*s).exp() for s in nodes]
        for j in range(18):
            dt=t[j+1]-t[j]
            C,F=jets(dt,0,1)
            ts=[t[j]+dt*s for s in nodes]
            angles=[(a.cos(),a.sin()) for a in ts]
            pp,qq=[],[]
            for v in y:
                d=arb_mat([[B(float(v[k%2,l%2,i+k//2,j+l//2])) for l in range(4)] for k in range(4)])
                pp.append((D*d*C.transpose()).entries())
                qq.append((A*d*F.transpose()).entries())
            samples=zip(zip(*pp),zip(*qq))
            rows={n:next(it) for n,it in iters.items()}
            for r,wx in zip(rr,weights):
                for (co,sn),wt in zip(angles,weights):
                    a,b=next(samples)
                    p,q=modes(a),modes(b)
                    p[0]+=(r-1/r)*sn
                    q[0]+=(r-2+1/r)*co
                    p.extend([p[1].conjugate()])
                    q.extend([q[1].conjugate()])
                    w=2*dx*dt*wx*wt
                    for n in probes:
                        check(7<=n<=16)
                        P,Q,l,m,Y,W,L=next(rows[n])
                        diag=sum(q[k]*q[n-k]-p[k]*p[n-k] for k in range(n-8,9))
                        mix=sum(q[k]*p[n-k] for k in range(n-8,9))
                        v=l*diag-m*mix
                        if n<=8:
                            mass[n]+=w*(Q*q[n]+P*p[n])
                            v+=(Y*q[n]+W*p[n])/50
                        force[n]+=w*v/r**2
                        dual[n]+=w*(square(L)/r**2+n*(square(P)+square(Q))/4)/2
    check(32*B(10)**20*B(".18")**20/2432902008176640000<B("1e-11"))
    delta=B(0,"1e-11")
    return {n:(force[n]+Z(delta,delta),mass[n]+Z(delta,delta) if n<=8 else Z(0),
               (dual[n]+delta).sqrt()) for n in probes}


if __name__=="__main__":
    tests_used={7:np.load("seventh.npy"),9:np.load("ninth.npy")}
    for n,(f,m,g) in compute("eighth480.npz",tests_used).items():
        res=f-I*n*B.pi()*B(".16367740011009627")*m
        print(n,f,m,g,res,abs(res)/g)
        if n==7:
            check(abs(res)/g<B("7e-11"))
        if n==9:
            check(m==0 and abs(f.real)>B(".0003679")*g)
