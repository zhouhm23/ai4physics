"""Phase measurement on radial cells 120 through 177."""
from wide_data import B,Z,I,acb_mat,check,data,evaluation,derivative,block
from floor_mean import basis,nodes,weights


def probe(row):
    def ramp(i,m):
        s=B(min(max(i,0),m))/m
        return s**3*(10-15*s+6*s*s)
    a=[[Z(0)]*57 for _ in range(181)]
    for i in range(123,178):
        for j in range(23):
            a[i][j]=(row[i][j].real+B(".0195"))*ramp(i-122,12)*ramp(178-i,12)*ramp(23-j,8)
            check(abs(a[i][j])<1)
    return a


def moment():
    x,t,_,core,_=data()
    test=probe(core[1])
    X=[list(map(acb_mat,basis(x,i)[:3])) for i in range(178)]
    T=[[acb_mat(m.transpose()) for m in basis(t,j)[:3]] for j in range(54)]
    M=F=Z(0)
    G=Z(0)
    speed=peak=norm=N=B(0)
    check(t[23]<B(".4"))
    E=list(map(acb_mat,evaluation(x)))
    A=[acb_mat(m.transpose()) for m in evaluation(t)]
    for i in range(120,178):
        h=x[i+1]-x[i]
        rr=[(x[i]+v*h).exp() for v in nodes]
        for j in range(23):
            k=t[j+1]-t[j]
            ang=[t[j]+v*k for v in nodes]
            check(B(".01")<h<B(".15") and B(".01")<k<B(".15"))
            def samples(row,lap):
                u=block(row,i,j)
                P=X[i][1]*u*T[j][0]
                Q=X[i][0]*u*T[j][1]
                if not lap:return P.entries(),Q.entries()
                R=X[i][2]*u*T[j][0]+X[i][0]*u*T[j][2]
                return P.entries(),Q.entries(),R.entries()
            cols=[samples(z,n==1) for n,z in enumerate(core)]
            pats=list(zip(*(m[0] for m in cols)))
            qats=list(zip(*(m[1] for m in cols)))
            laps=cols[1][2]
            P,Q,R=samples(test,True)
            u=block(test,i,j)
            f=(X[i][1]*u*T[j][1]-X[i][0]*u*T[j][1]).entries()
            g=(X[i][0]*u*T[j][2]+2*X[i][1]*u*T[j][0]-X[i][2]*u*T[j][0]).entries()
            b=E[i]*u*A[j]
            D=acb_mat(derivative(h))
            C=acb_mat(derivative(k).transpose())
            speed=max(speed,max(((abs(y)+abs(z))*(-x[i]).exp()).upper()
                                  for y,z in zip((D*b).entries(),(b*C).entries())))
            check(all(abs(z)*(-2*x[i]).exp()<10
                      for z in ((D*D*b+b*C*C)/2).entries()))
            l=D*b*C-b*C
            m=(b*C*C+2*D*b-D*D*b)/2
            peak=max(peak,max(((abs(y)+abs(z))*(-2*x[i]).exp()).upper()
                               for y,z in zip(l.entries(),m.entries())))
            for ix,(wx,r) in enumerate(zip(weights,rr)):
                for it,(wt,a) in enumerate(zip(weights,ang)):
                    o=16*ix+it
                    p,q=list(pats[o]),list(qats[o])
                    s,c=a.sin(),a.cos()
                    p[0]+=(r-1/r)*s
                    q[0]+=(r-2+1/r)*c
                    w=2*wx*wt*h*k
                    diag=2*sum(q[n]*q[n-1].conjugate()-p[n]*p[n-1].conjugate() for n in range(1,17))
                    mix=sum(q[n]*p[n-1].conjugate()+p[n]*q[n-1].conjugate() for n in range(1,17))
                    M+=w*(P[o]*p[1]+Q[o]*q[1])
                    F+=w*(f[o]*diag-g[o]*mix-R[o]*laps[o]/50)/r**2
                    dp,dq=p[0]-p[2],q[0]-q[2]
                    G+=w*(2*f[o]*(Q[o]*dq-P[o]*dp)-g[o]*(Q[o]*dp+P[o]*dq)-R[o]**2/50)/r**2
                    N+=w*(abs(P[o])**2+abs(Q[o])**2)
                    norm+=w*(abs(p[16])**2+abs(q[16])**2)
    err=B(0,"1e-11")
    F+=Z(err,err)
    radius=B(".0003")/(17*B(".005")).sqrt()
    delta=peak*(radius**2+2*radius*norm.sqrt())/abs(M)
    G+=Z(err,err)
    W=B(".5142080548")
    drift=F/M-I*W
    slope=(I*G+(W+B(0,".0000005"))*N)/M
    print("mass, drift, slope, feedback",M,drift,slope,delta)
    print("stats",N,speed,peak,norm.sqrt())
    check(N<B("3.462"))
    check(abs(M)>B("2.47") and norm.sqrt()<B("3e-9"))
    check(speed<B(".21") and peak<B(".075"))
    check(abs(drift)<B("1e-10") and delta<B("3.18e-8"))
    check(slope.real>B(".49") and abs(slope.imag)<B(".01"))
    check(B(".163677495")*B.pi()<W-B("3.6e-8"))
    check(B(".163677519")*B.pi()>W+B("3.6e-8"))


if __name__=="__main__":
    moment()
