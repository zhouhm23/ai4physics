"""A steady test giving a local distance floor at every frequency."""
from probe_bound import np, B, arb_mat, check
from functools import lru_cache

order=16
rule=[B.legendre_p_root(order,j,weight=True) for j in range(order)]
nodes=[(1+x)/2 for x,w in rule]
weights=[w/2 for x,w in rule]


def basis(grid,j):
    # Four nonzero cubic splines on interval j and their derivatives.
    t=[grid[0]]*3+grid+[grid[-1]]*3
    h=grid[j+1]-grid[j]
    x=[grid[j]+h*z for z in nodes]
    @lru_cache(None)
    def local(i,k,m):
        if i>j+3 or i+k<j+3 or m>k:
            return [B(0)]*order
        if not k:
            return [B(1)]*order
        a=t[i+k]-t[i]
        b=t[i+k+1]-t[i+1]
        u=local(i,k-1,max(0,m-1))
        v=local(i+1,k-1,max(0,m-1))
        if m:
            return [k*((p/a if a>0 else 0)-(q/b if b>0 else 0)) for p,q in zip(u,v)]
        return [((z-t[i])*p/a if a>0 else 0)+((t[i+k+1]-z)*q/b if b>0 else 0)
                for p,q,z in zip(u,v,x)]
    return [arb_mat([local(i,3,m) for i in range(j,j+4)]).transpose() for m in range(4)]


def jets(h,offset,split):
    def row(v):
        x=(offset+v)/split
        y=1-x
        return ([y*y*(1+2*x),x*y*y*h,x*x*(1+2*y),-x*x*y*h],
                [-6*x*y/h,y*(1-3*x),6*x*y/h,x*(3*x-2)])
    return [arb_mat([row(z)[k] for z in nodes]) for k in range(2)]


def verify(source,test):
    with np.load(source) as f:
        x=list(map(B,map(float,f["x"])))
        t=list(map(B,map(float,f["t"])))
        a=f["jets"]
    fine=len(t)==29
    check(len(x)==47 and len(t) in (15,29) and t[0]==0 and t[-1]<1)
    check(x[0].exp()>3 and x[-1].exp()<23)
    check(a.shape==(13,2,2,47,len(t)) and abs(a).max()<100)
    for k,v in enumerate(a):
        check(not v[:,((k+1)//2)%2,:,0].any())
    check(all(B(".02")<r-l<B(".06") for l,r in zip(x,x[1:])))
    check(all(B(".02")/(2 if fine else 1)<r-l<B(".06") for l,r in zip(t,t[1:])))
    b=np.load(test)
    check(b.shape==(43,26) and abs(b).max()<.0001)
    z=[[B(0) for j in range(31)] for i in range(49)]
    for i,row in enumerate(b,3):
        z[i][2:28]=list(map(B,map(float,row)))
        z[i][1]=z[i][2]/3
    g=t if fine else [u for l,r in zip(t,t[1:]) for u in (l,(l+r)/2)]+[t[-1]]
    check(g[2]==2*g[1])
    split=1 if fine else 2
    def derivative(rows,grid,k=3):
        knots=[grid[0]]*k+grid+[grid[-1]]*k
        return [[k*(b-a)/(knots[i+k+1]-knots[i+1]) for a,b in zip(l,r)]
                for i,(l,r) in enumerate(zip(rows,rows[1:]))]
    def maximum(rows):
        return max(abs(v).upper() for row in rows for v in row)
    dx=derivative(z,x)
    dt=derivative(list(zip(*z)),g)
    quad=(maximum(derivative(list(zip(*dx)),g))+maximum(dt)+maximum(dx)
          +(maximum(derivative(dx,x,2))+maximum(derivative(dt,g,2)))/2)/9
    check(quad<B('.0061'))
    angular=[]
    for j in range(28):
        rt=[g[j]+(g[j+1]-g[j])*v for v in nodes]
        angular.append((basis(g,j),jets(t[j//split+1]-t[j//split],j%split,split),
                        [(v.sin(),v.cos()) for v in rt]))
    residual=energy=B(0)
    for i in range(46):
        h=x[i+1]-x[i]
        X=basis(x,i)
        A,D=jets(h,0,1)
        radius=[(x[i]+h*v).exp() for v in nodes]
        for j,(T,(C,F),angles) in enumerate(angular):
            coeff=arb_mat([row[j:j+4] for row in z[i:i+4]])
            def op(u,v):
                return X[u]*coeff*T[v].transpose()
            l=op(1,1)-op(0,1)
            m=op(0,2)+2*op(1,0)-op(2,0)
            lt=op(2,1)+op(0,3)
            lx=op(3,0)+op(1,2)-2*(op(2,0)+op(0,2))
            p,q=[],[]
            for v in a:
                d=arb_mat([[B(float(v[k%2,n%2,i+k//2,j//split+n//2])) for n in range(4)] for k in range(4)])
                p.append((D*d*C.transpose()).entries())
                q.append((A*d*F.transpose()).entries())
            vals=zip(l.entries(),m.entries(),lt.entries(),lx.entries(),zip(*p),zip(*q))
            for wx,r in zip(weights,radius):
                for wt,(sn,co) in zip(weights,angles):
                    L,M,Y,Z,P,Q=next(vals)
                    u=Q[0]+(r-2+1/r)*co
                    v=P[0]+(r-1/r)*sn
                    uu=u*u+2*sum(hh*hh for hh in Q[1:])
                    vv=v*v+2*sum(hh*hh for hh in P[1:])
                    uv=u*v+2*sum(hh*kk for hh,kk in zip(P[1:],Q[1:]))
                    weight=2*h*(g[j+1]-g[j])*wx*wt/r**2
                    residual+=weight*(L*(uu-vv)-M*uv+(u*Y+v*Z)/50)
                    energy+=weight/r**2*((4*L*L+M*M)*(uu+vv)+
                            ((2*L*u-M*v)*Y+(-2*L*v-M*u)*Z)/25+(Y*Y+Z*Z)/2500)
    remainder=16*B(10)**20*B(".18")**20*B(2)/2432902008176640000
    check(remainder<B("1e-11"))
    residual+=B(0,"1e-11")
    energy+=B(0,"1e-11")
    if fine:
        check(abs(residual)<B("1.1e-11"))
        print(source,residual,energy,quad)
        return
    eta=B(".00051") if source=="probe.npz" else B(".00052")
    check(abs(residual)>eta*(energy.sqrt()+quad*eta))
    print(source,residual,energy,quad,eta)


if __name__=="__main__":
    for name in ("probe.npz","moment60.npz","angular60.npz"):
        verify(name,"floor.npy")
