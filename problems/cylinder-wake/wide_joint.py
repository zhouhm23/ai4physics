"""Weak frequency and mean-force measurements of the exact wide trial."""
from wide_data import B,Z,I,acb_mat,check,data,evaluation,derivative,block
from floor_mean import basis,nodes,weights


def probe():
    a=[[Z(0)]*57 for i in range(181)]
    for i in range(43,84):
        for j in range(25):
            a[i][j]=(1-(B(i-63)/21)**2)**3*(1-(B(max(j-1,0))/24)**2)**3
    return a


def moment(first):
    x,t,_,core,_=data()
    test=probe()
    X=[list(map(acb_mat,basis(x,i)[:3])) for i in range(84)]
    T=[[acb_mat(m.transpose()) for m in basis(t,j)[:3]] for j in range(54)]
    M=F=Z(0)
    G=Z(0)
    speed=peak=norm=N=B(0)
    L=x[12]
    if first:
        E=list(map(acb_mat,evaluation(x)))
        A=[acb_mat(m.transpose()) for m in evaluation(t)]
    else:
        peak=B("1.5")/L+3/L**2
    for i in (range(40,84) if first else range(12)):
        h=x[i+1]-x[i]
        rr=[(x[i]+v*h).exp() for v in nodes]
        for j in range(25 if first else 54):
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
            cols=[samples(z,n==int(first)) for n,z in enumerate(core)]
            pats=list(zip(*(m[0] for m in cols)))
            qats=list(zip(*(m[1] for m in cols)))
            laps=cols[int(first)][2]
            if first:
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
                if not first:
                    u=(x[i]+nodes[ix]*h)/L
                    d=6*u*(u-1)/L
                    dd=(12*u-6)/L**2
                for it,(wt,a) in enumerate(zip(weights,ang)):
                    o=16*ix+it
                    p,q=list(pats[o]),list(qats[o])
                    s,c=a.sin(),a.cos()
                    p[0]+=(r-1/r)*s
                    q[0]+=(r-2+1/r)*c
                    w=2*wx*wt*h*k
                    if first:
                        diag=2*sum(q[n]*q[n-1].conjugate()-p[n]*p[n-1].conjugate() for n in range(1,17))
                        mix=sum(q[n]*p[n-1].conjugate()+p[n]*q[n-1].conjugate() for n in range(1,17))
                        M+=w*(P[o]*p[1]+Q[o]*q[1])
                        F+=w*(f[o]*diag-g[o]*mix-R[o]*laps[o]/50)/r**2
                        dp,dq=p[0]-p[2],q[0]-q[2]
                        G+=w*(2*f[o]*(Q[o]*dq-P[o]*dp)-g[o]*(Q[o]*dp+P[o]*dq)-R[o]**2/50)/r**2
                        N+=w*(abs(P[o])**2+abs(Q[o])**2)
                        norm+=w*(abs(p[16])**2+abs(q[16])**2)
                    else:
                        diag=q[0]**2-p[0]**2+2*sum(abs(q[n])**2-abs(p[n])**2 for n in range(1,17))
                        mix=q[0]*p[0]+2*sum((p[n]*q[n].conjugate()).real for n in range(1,17))
                        lap=laps[o]+2*s
                        F+=w*((2*d+dd)*s*lap/50-d*c*diag-dd*s*mix)/r
    err=B(0,"1e-11")
    F+=Z(err,err)
    radius=B(".0003")/(17*B(".005")).sqrt()
    if first:
        delta=peak*(radius**2+2*radius*norm.sqrt())/abs(M)
        G+=Z(err,err)
        W=B(".5142080548")
        drift=F/M-I*W
        slope=(I*G+(W+B(0,".0000005"))*N)/M
        print("mass, drift, slope, feedback",M,drift,slope,delta)
        check(N<B("3.462"))
        check(abs(M)>1 and norm.sqrt()<B(".000007"))
        check(speed<1 and peak<1)
        check(abs(drift)<B("1e-10") and delta<B("2.72e-7"))
        check(slope.real>1 and abs(slope.imag)<B(".4"))
        check(B(".16367734")*B.pi()<W-B(".0000005"))
        check(B(".16367767")*B.pi()>W+B(".0000005"))
    else:
        print("force, strain, feedback",F,peak,peak*radius**2)
        check(abs(F.real+B("1.31632751"))+peak*radius**2<B(".00000782"))


if __name__=="__main__":
    moment(True)
    moment(False)
