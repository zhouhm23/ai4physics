"""Bounds on the first radial strip in the exact spline trial."""
from wide_data import B,Z,I,check,data,evaluation,derivative,block,bern,arb_mat,acb_mat
from functools import reduce


def hull(m):
    return reduce(lambda a,b:a.union(b),m.entries())


def strip(L):
    x,t,_,u,_=data()
    check(L<x[1])
    A=arb_mat([bern(B(k)/3) for k in range(4)])
    S=A.inv()*arb_mat([bern((L*B(k)/3)/x[1]) for k in range(4)])
    X=acb_mat(S*evaluation(x)[0])
    D=acb_mat(derivative(L))
    r=B(1).union(L.exp())
    speed=osc=total=B(0)
    trace=B(0)
    for j,(a,b,T) in enumerate(zip(t,t[1:],evaluation(t))):
        F=acb_mat(derivative(b-a).transpose())
        T=acb_mat(T.transpose())
        s,c=a.union(b).sin(),a.union(b).cos()
        U=W=H=J=B(0)
        for n,row in enumerate(u):
            z=X*block(row,0,j)*T
            P,Q=D*z,z*F
            lap=D*P+Q*F
            p,q,pp,qq,pq,Y,R=map(hull,(P,Q,D*P,Q*F,P*F,lap*F,2*lap-D*lap))
            if n%2==0 and j in (0,53):
                edge=max(abs(lap[k,0 if j==0 else 3]).upper() for k in range(4))
                trace+=(1 if not n else 2)*edge**2
            if not n:
                p+=(r-1/r)*s
                q+=(r-1)**2/r*c
                pp+=(r+1/r)*s
                qq-=(r-1)**2/r*s
                pq+=(r-1/r)*c
                Y+=2*c
                R+=4*s
            def length(*args):
                return sum(abs(v).upper()**2 for v in args).sqrt()
            m=2 if n else 1
            V=length(p,q)
            U+=m*V
            if n:W+=2*V
            H+=m*length(pq-q,qq+p,p-pp,q-pq)**2
            J+=m*length(I*n*B(".514",".001")*q/r-Y/(50*r**3),
                        -I*n*B(".514",".001")*p/r-R/(50*r**3))**2
        speed=max(speed,U.upper())
        osc=max(osc,W.upper())
        total+=2*(b-a)*L*(2*L).exp()*(J.sqrt()+U*H.sqrt())**2
    check(trace.sqrt()<B("1e-7"))
    print(L,speed,osc,total.sqrt())


    return speed,osc,total.sqrt()


def force(L):
    from floor_mean import basis,nodes,weights
    x,t,_,u,_=data()
    g=L/x[1]
    A=arb_mat([bern(v*g) for v in nodes])
    X=[acb_mat(A*m*evaluation(x)[0]) for m in
       (arb_mat([[int(i==j) for j in range(4)] for i in range(4)]),
        derivative(x[1]),derivative(x[1])**2)]
    val=Z(0)
    for j,(a,b) in enumerate(zip(t,t[1:])):
        T=[acb_mat(m.transpose()) for m in basis(t,j)[:3]]
        px=[]
        qt=[]
        for n,row in enumerate(u):
            z=block(row,0,j)
            px.append((X[1]*z*T[0]).entries())
            qt.append((X[0]*z*T[1]).entries())
            if not n:lap=(X[2]*z*T[0]+X[0]*z*T[2]).entries()
        for i,(v,wx) in enumerate(zip(nodes,weights)):
            r=(L*v).exp()
            d=6*v*(v-1)/L
            dd=(12*v-6)/L**2
            for k,(l,wt) in enumerate(zip(nodes,weights)):
                m=16*i+k
                angle=a+(b-a)*l
                s,c=angle.sin(),angle.cos()
                p,q=[z[m] for z in px],[z[m] for z in qt]
                p[0]+=(r-1/r)*s
                q[0]+=(r-2+1/r)*c
                diag=q[0]**2-p[0]**2+2*sum(abs(q[n])**2-abs(p[n])**2 for n in range(1,17))
                mix=q[0]*p[0]+2*sum((p[n]*q[n].conjugate()).real for n in range(1,17))
                val+=2*L*(b-a)*wx*wt*((2*d+dd)*s*(lap[m]+2*s)/50-d*c*diag-dd*s*mix)/r
    print(val)
    check(abs(val+B("1.40947342"))<B("1e-8"))


if __name__=="__main__":
    L=B(".003")
    speed,osc,total=strip(L)
    check(speed<B(".033") and osc<B(".0051") and total<B(".12"))
    check(strip(2*L)[0]<B(".07"))
    force(L)
