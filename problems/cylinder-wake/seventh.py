"""Seventh mode momentum on a rectangular subwindow of the refined archive."""
from pair_bound import B,Z,I,arb_mat,square,modes,np,check,acb_mat,jets,weights,nodes,table,quadratic


def integral(x,t,data,coeff):
    check(coeff.shape==(29,15) and abs(coeff).max()<.03)
    g=x
    v=[[Z(0) for j in range(21)] for i in range(35)]
    for i,row in enumerate(coeff,3):
        v[i][3:18]=[Z(float(c.real),float(c.imag)) for c in row]
    C=quadratic(g,t,v)
    angular=[]
    for j in range(18):
        h=t[j+1]-t[j]
        u=[t[j]+h*y for y in nodes]
        angular.append((table(t,j),jets(h,0,1),[(a.cos(),a.sin()) for a in u]))
    F=Z(0)
    norm=energy=low=dual=B(0)
    for i in range(len(g)-1):
        k=i
        h=g[i+1]-g[i]
        X=table(g,i)
        A,D=jets(x[k+1]-x[k],0,1)
        radius=[(g[i]+h*u).exp() for u in nodes]
        for j,(T,(H,J),angles) in enumerate(angular):
            def block(y):
                return acb_mat([row[j:j+4] for row in y[i:i+4]])
            phi=block(v)
            def op(a,b,d=phi):
                return X[a]*d*T[b].transpose()
            P=op(1,0)
            Q=op(0,1)
            L=op(1,1)-Q
            K=op(0,2)+2*P-op(2,0)
            Y=op(2,1)+op(0,3)
            W=op(3,0)+op(1,2)-2*(op(2,0)+op(0,2))
            vals=zip(*(a.entries() for a in (P,Q,L,K,Y,W,op(2,0)+op(0,2))))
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
                    P,Q,l,m,Y,W,L=next(vals)
                    weight=2*wx*wt*h*(t[j+1]-t[j])
                    diag=sum(q[n]*q[7-n]-p[n]*p[7-n] for n in range(1,7))
                    mix=sum(q[n]*p[7-n] for n in range(1,7))
                    F+=weight*(l*diag-m*mix)/rr
                    a=Y/(50*rr)-I*7*B(".514")*Q
                    b=W/(50*rr)-I*7*B(".514")*P
                    u=a+(2*l*q[0]-m*p[0])/rr
                    w=b-(2*l*p[0]+m*q[0])/rr
                    e=sum(square(2*l*y-m*z)+square(2*l*z+m*y)
                          for y,z in zip(q[1:],p[1:]))/rr**2
                    var=2*sum(square(y) for y in p[1:]+q[1:])
                    total=square(u)+square(w)+(4*square(l)+square(m))*var/rr**2
                    energy+=weight*total/2
                    low+=weight*e/2
                    norm+=weight*(square(P)+square(Q))/2
                    dual+=weight*square(L)/(2*rr)
    print("raw",F,low,energy,norm,dual,C)
    check(C<1)
    check(32*B(10)**20*B(".18")**20/2432902008176640000<B("1e-11"))
    delta=B(0,"1e-11")
    force=abs(F.real+delta)
    D=(energy+delta).sqrt()
    Dl=(low+delta).sqrt()
    Dh=(energy-low+2*delta).sqrt()
    N=(norm+delta).sqrt()
    G=(dual+7*norm/4+3*delta).sqrt()
    print(force,D,Dl,Dh,N,G,C)
    return force,D,Dl,Dh,N,G,C


def run():
    with np.load("refined480.npz") as f:
        x,t=[list(map(B,map(float,f[key]))) for key in ("x","t")]
        y=f["jets"]
    check(len(x)==93 and len(t)==29 and t[0]==0 and t[-1]<1)
    check(x[0].exp()>3 and x[-1].exp()<23)
    check(y.shape==(13,2,2,93,29) and abs(y).max()<100)
    for k,v in enumerate(y):
        check(not v[:,((k+1)//2)%2,:,0].any())
    for grid in (x,t):
        check(all(B(".01")<r-l<B(".06") for l,r in zip(grid,grid[1:])))
    F,D,L,H,N,G,C=integral(x[:33],t[:19],y,np.load("seventh.npy"))
    check(F>B(".00142")*G)
    check(D<B(".585") and N<B(".157") and G<B("1.001"))
    check(L<B(".31149") and H<B(".49492") and C<B(".843"))
    check(F>B(".0014208"))
    y0=B("1e-6")
    change=7*B(".002")*N
    r=B(".0024")
    check(F>G*y0+r*(D+change+C*r))
    for a,b in [(".0045","0"),(".001",".00221"),(".0001",".00277")]:
        a,b=B(a),B(b)
        check(F>G*y0+L*a+(H+change)*b+C*(a*a+b*b))


if __name__=="__main__":
    run()
