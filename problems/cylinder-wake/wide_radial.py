"""First angular mean equation on the innermost log-radius cell."""
from wide_data import data,B,Z,block,arb_mat,acb_mat,bern,evaluation,derivative,check
from floor_mean import basis,nodes,weights
from flint import arb_poly as P,ctx


def moments():
    x,t,_,core,_=data()
    H=x[1]
    check(B(".064")<H<B(".065"))
    a=[B(i)/6 for i in range(7)]
    X=arb_mat([bern(u) for u in a])
    D=derivative(H)
    Y=[acb_mat(m*evaluation(x)[0]) for m in (X,X*D,X*D*D)]
    out=[[B(0) for _ in a] for _ in range(5)]
    for j,(c,d) in enumerate(zip(t,t[1:])):
        check(B(".01")<d-c<B(".15"))
        T=[acb_mat(m.transpose()) for m in basis(t,j)[:3]]
        p,q=[],[]
        for n,row in enumerate(core):
            u=block(row,0,j)
            p.append((Y[1]*u*T[0]).entries())
            q.append((Y[0]*u*T[1]).entries())
            if not n:
                lap=(Y[2]*u*T[0]+Y[0]*u*T[2]).entries()
        for k,(z,w) in enumerate(zip(nodes,weights)):
            t0=c+(d-c)*z
            s,h=t0.sin(),t0.cos()
            for i in range(7):
                m=16*i+k
                l,r=[v[m] for v in p],[v[m] for v in q]
                diag=r[0].real**2-l[0].real**2+2*sum(abs(v)**2-abs(u)**2 for u,v in zip(l[1:],r[1:]))
                mix=r[0].real*l[0].real+2*sum((v*u.conjugate()).real for u,v in zip(l[1:],r[1:]))
                for o,v in zip(out,(s*lap[m].real,h*diag,s*mix,(2*t0).cos()*r[0].real,-(2*t0).sin()*l[0].real)):
                    o[i]+=2*(d-c)*w*v
    err=B(0,"1e-20")
    return H,[P.interpolate(a,[v+err for v in row]) for row in out]


def fields():
    H,(L,A,Q,R,T)=moments()
    u=P([0,H])
    def exp(k):
        z=P([1])
        for j in range(18,0,-1):
            z=1+k*u*z*(B(1)/j)
        return z
    m=exp(-1)
    p,q=exp(1)-m,exp(1)+m-2
    L+=2*B.pi()
    A+=q*R+p*T
    Q-=(p*R+q*T)*B(".5")
    d=m*((L.derivative()*(1/H)-3*L)*B(".02")+Q-Q.derivative()*(1/H)+A)
    return H,d,R,T


def verify():
    H,d,R,T=fields()
    G=(-B("1.31632751")-d).integral()*(H*50/B.pi())
    G-=P([G.integral()(B(1))])
    g=G.integral()*H
    f=g.integral()*H
    def peak(y):
        return max(abs(y(B(i).union(B(i+1))/1024)).upper() for i in range(1024))
    print([peak(y) for y in (R,T,G,g,f)],f(B(1)))
    for y,b in zip((R,T,G,g),(".066",".96",".018",".000113")):
        check(peak(y)+B("1e-12")<B(b))
    check(abs(f(B(1)))+B("1e-12")<B("8e-8"))


if __name__=="__main__":
    verify()
