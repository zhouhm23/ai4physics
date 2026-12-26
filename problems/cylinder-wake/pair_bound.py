"""One frequency-sensitive and one nearly mass-free interior momentum test."""
from probe_bound import B, Z, I, arb_mat, square, modes, np, check
from flint import acb_mat
from floor_mean import basis, jets, weights, nodes


def complex_rows(a):
    return [[Z(float(v.real),float(v.imag)) for v in row] for row in a]


def coefficients(data,n):
    m=(n-3)*27
    check(data.shape==(m+(n+1)*29,) and abs(data).max()<.2)
    v=np.zeros((n+3,31),complex)
    v[3:-3,1:-3]=data[:m].reshape(n-3,27)
    v[:,0]=v[:,1]
    p=np.zeros_like(v)
    p[1:-1,1:-1]=data[m:].reshape(n+1,29)
    return complex_rows(v),complex_rows(p)


def quadratic(x,t,z):
    def diff(rows,grid,k=3):
        knots=[grid[0]]*k+grid+[grid[-1]]*k
        return [[k*(b-a)/(knots[i+k+1]-knots[i+1]) for a,b in zip(l,r)]
                for i,(l,r) in enumerate(zip(rows,rows[1:]))]
    def peak(rows,index):
        return max(abs(v).upper() for row in rows[index:index+4] for v in row)
    dx=diff(z,x)
    dt=diff(list(zip(*z)),t)
    dxx=diff(dx,x,2)
    dtt=list(zip(*diff(dt,t,2)))
    dxt=list(zip(*diff(list(zip(*dx)),t)))
    dt=list(zip(*dt))
    return max(((peak(dxt,i)+peak(dt,i)+peak(dx,i)
                 +(peak(dxx,i)+peak(dtt,i))/2)*(-2*xi).exp()).upper()
               for i,xi in enumerate(x[:-1]))


def table(grid,j):
    return list(map(acb_mat,basis(grid,j)))


def integral(x,t,data,coeff,split):
    g=x if split==1 else [v for a,b in zip(x,x[1:]) for v in (a,(a+b)/2)]+[x[-1]]
    v,pressure=coefficients(coeff,len(g)-1)
    C=quadratic(g,t,v)
    angular=[]
    for j in range(28):
        h=t[j+1]-t[j]
        u=[t[j]+h*y for y in nodes]
        angular.append((table(t,j),jets(h,0,1),[(a.cos(),a.sin()) for a in u]))
    M=F=Z(0)
    norm=energy=B(0)
    for i in range(len(g)-1):
        k=i//split
        h=g[i+1]-g[i]
        X=table(g,i)
        A,D=jets(x[k+1]-x[k],i%split,split)
        radius=[(g[i]+h*u).exp() for u in nodes]
        for j,(T,(H,J),angles) in enumerate(angular):
            def block(y):
                return acb_mat([row[j:j+4] for row in y[i:i+4]])
            phi=block(v)
            chi=block(pressure)
            def op(a,b,d=phi):
                return X[a]*d*T[b].transpose()
            P=op(1,0)
            Q=op(0,1)
            L=op(1,1)-Q
            K=op(0,2)+2*P-op(2,0)
            Y=op(2,1)+op(0,3)
            W=op(3,0)+op(1,2)-2*(op(2,0)+op(0,2))
            vals=zip(*(a.entries() for a in (P,Q,L,K,Y,W,op(1,0,chi),op(0,1,chi))))
            pp,qq=[],[]
            for array in data:
                d=arb_mat([[B(float(array[a%2,b%2,k+a//2,j+b//2])) for b in range(4)] for a in range(4)])
                pp.append((D*d*H.transpose()).entries())
                qq.append((A*d*J.transpose()).entries())
            fields=zip(zip(*pp),zip(*qq))
            for r,wx in zip(radius,weights):
                rr=r*r
                for (co,sn),wt in zip(angles,weights):
                    y,z=next(fields)
                    p,q=modes(y),modes(z)
                    p[0]+=(r-1/r)*sn
                    q[0]+=(r-2+1/r)*co
                    P,Q,l,m,Y,W,c,d=next(vals)
                    weight=2*wx*wt*h*(t[j+1]-t[j])
                    diag=2*sum(q[n]*q[n-1].conjugate()-p[n]*p[n-1].conjugate() for n in range(1,7))
                    mix=sum(q[n]*p[n-1].conjugate()+p[n]*q[n-1].conjugate() for n in range(1,7))
                    M+=weight*(q[1]*Q+p[1]*P)
                    F+=weight*(l*diag-m*mix+(Y*q[1]+W*p[1])/50)/rr
                    a=Y/(50*rr)-I*B(".514")*Q+c
                    b=W/(50*rr)-I*B(".514")*P-d
                    u=a+(2*l*q[0]-m*p[0])/rr
                    w=b-(2*l*p[0]+m*q[0])/rr
                    var=2*sum(square(y) for y in p[1:]+q[1:])
                    total=square(u)+square(w)+(4*square(l)+square(m))*var/rr**2
                    second=sum(y[1]*y[1]+2*sum(y[n]*y[n-2].conjugate() for n in range(2,7)) for y in (p,q))
                    cross=(4*l*l+m*m)*second/rr**2+2*(a*(2*l*q[2]-m*p[2])-b*(2*l*p[2]+m*q[2]))/rr
                    energy+=weight*(total+(-1 if split==1 else 1)*cross.real)/2
                    norm+=weight*(square(P)+square(Q))/2
    check(C<1)
    check(32*B(10)**19*B(".18")**20/2432902008176640000<B("1e-12"))
    delta=B(0,"1e-12")
    M+=Z(delta,delta)
    F+=Z(delta,delta)
    D=(energy+delta).sqrt()
    N=(norm+delta).sqrt()
    print(split,M,F,D,N,C,flush=True)
    return M,F,D,N,C


def run():
    with np.load("angular60.npz") as f:
        x,t=[list(map(B,map(float,f[key]))) for key in ("x","t")]
        y=f["jets"]
    check(len(x)==47 and len(t)==29 and t[0]==0 and t[-1]<1)
    check(x[0].exp()>3 and x[-1].exp()<23)
    check(y.shape==(13,2,2,47,29) and abs(y).max()<100)
    for k,v in enumerate(y):
        check(not v[:,((k+1)//2)%2,:,0].any())
    for grid,h in [(x,".02"),(t,".01")]:
        check(all(B(h)<r-l<B(".06") for l,r in zip(grid,grid[1:])))
    with np.load("probe_pair.npz") as f:
        first=integral(x,t,y,f["mass"],1)
        second=integral(x,t,y,f["defect"],2)
    m,f,D,N,C=first
    check(m.real>B(".999"))
    s=f.imag/m.real
    for radius,lo,hi in [
            (".0001765",None,None),
            (".0002",".1635236",".1635348"),
            (".001",".1635012",".1635572"),
            (".005",".1633886",".1636698"),
            (".018",".1630158",".1640426"),
            (".049",".16208",".16498")]:
        r=B(radius)
        check(m.real>N*r)
        h=r*(D+C*r+N*abs(s-B(".514")))/(m.real-N*r)
        if lo is None:
            u,v,d,n,c=second
            check(abs(v.real+s*u.imag)-h*abs(u.imag)>r*(d+c*r+n*(abs(s-B(".514"))+h)))
        else:
            check(B(lo)<(s-h)/B.pi() and (s+h)/B.pi()<B(hi))
        print(radius,(s-h)/B.pi(),(s+h)/B.pi())


if __name__=="__main__":
    run()
