"""Solenoidal residual in the first complete spline strip."""
from wide_data import B,Z,I,check,data,block,arb_mat,acb_mat,acb_poly
from floor_mean import basis,nodes,weights


def leg(z):
    p=[B(1),2*z-1]
    for k in range(1,15):
        p.append(((2*k+1)*(2*z-1)*p[-1]-k*p[-2])/(k+1))
    return p


def axes(h):
    V=arb_mat([leg(u) for u in nodes])
    D=arb_mat([[V[j,i]*w*(2*i+1) for j,w in enumerate(weights)] for i in range(16)])
    S=arb_mat([[h*(int(i==j+1)-int(i==j-1))/(4*j+2) if i else 0
                for j in range(16)] for i in range(17)])
    return [acb_mat(a) for a in (V,D,S)]


def convolution(z):
    return acb_poly([u.conjugate() for u in z[:0:-1]]+list(z))


def forcing(raw,i0=0):
    x,t,_,core,_=raw
    X=list(map(acb_mat,basis(x,i0)))
    r=[(x[i0]+(x[i0+1]-x[i0])*u).exp() for u in nodes]
    fr=[]
    totals=[B(0)]*6
    for j,(a,b) in enumerate(zip(t,t[1:])):
        T=[acb_mat(m.transpose()) for m in basis(t,j)]
        jets=[[] for _ in range(7)]
        for n,row in enumerate(core):
            u=block(row,i0,j)
            z=[m*u for m in X]
            p,q=z[1]*T[0],z[0]*T[1]
            pp,qq,pq=z[2]*T[0],z[0]*T[2],z[1]*T[1]
            for out,A in zip(jets,(p,q,pq-q,qq+p,p-pp,
                          z[2]*T[1]+z[0]*T[3],2*(pp+qq)-z[3]*T[0]-z[1]*T[2])):
                out.append(A.entries())
        F=[[] for _ in core]
        G=[[] for _ in core]
        for l,R in enumerate(r):
            for k,v in enumerate(nodes):
                y=a+(b-a)*v
                s,c=y.sin(),y.cos()
                pairs=[]
                for col,base in zip(jets,((R-1/R)*s,(R+1/R-2)*c,
                     2*(1-1/R)*c,2*(1-1/R)*s,-2*s/R,2*c,4*s)):
                    vals=[p[16*l+k] for p in col]
                    vals[0]+=base
                    pairs.append(vals)
                p,q,d,e,f,Y,Z0=pairs
                P,Q,D,E,H=map(convolution,pairs[:5])
                A=Q*D-P*E
                C=Q*H+P*D
                for n in range(17):
                    wt=(1 if not n else 2)*2*(x[i0+1]-x[i0])*(b-a)*weights[l]*weights[k]
                    for i,z in enumerate((p[n],q[n],d[n],e[n],f[n],(d[n]+q[n])*s+p[n]*c)):
                        totals[i]+=wt*abs(z).upper()**2
                    z=I*n*B(".5142080548")
                    F[n].append(z*q[n]+(A[32+n]-Y[n]/50)/R**2)
                    G[n].append(-z*p[n]+(C[32+n]-Z0[n]/50)/R**2)
        fr.append([(acb_mat(16,16,p),acb_mat(16,16,q)) for p,q in zip(F,G)])
    print("norms",*[float(v.sqrt()) for v in totals])
    caps=((".2914",".024999",".42",".257","2.29",".388") if i0 else
          (".12091",".00494",".1874",".1136","3.082",".161"))
    for v,c in zip(totals,caps):
        check(v.sqrt()<B(c))
    return r,fr


def certify(i0=0):
    check(i0 in (0,1))
    raw=data()
    x,t,_,core,_=raw
    h=x[i0+1]-x[i0]
    check(B(".064")<h<B(".06438"))
    check(max(abs(z).upper() for u in core for row in u[i0:i0+4] for z in row)<B(".16" if i0 else ".06"))
    dt=[b-a for a,b in zip(t,t[1:])]
    check(min(dt)>B(".01") and max(dt)<B(".132"))
    V,D,S=axes(h)
    r,fr=forcing(raw,i0)
    radius=acb_mat([[r[i]*int(i==j) for j in range(16)] for i in range(16)])
    M=S*D*radius
    R=M*acb_mat([[1]]*16)
    norm=sum(R[i,0].real**2/(2*i+1) for i in range(17))
    def line(f):
        p=D*f*D.transpose()
        return [[p[i,0]-p[i,1],p[i,0]+p[i,1]] for i in range(3)]
    def sq(A):
        return sum(abs(v)**2*weights[j%16]/(2*(j//16)+1) for j,v in enumerate(A.entries()))
    sizes=[]
    for n,table in enumerate(zip(*fr)):
        a=[line(f) for f,g in table]
        for i in range(3):
            for j in range(1,len(a)):
                a[j-1][i][1]=a[j][i][0]=(a[j-1][i][1]+a[j][i][0])/2
            if n%2:
                a[0][i][0]=a[-1][i][1]=Z(0)
        terms=[]
        mean=Z(0)
        for (f,g),vals,d in zip(table,a,dt):
            check(all(abs(z)<10 for row in vals for z in row))
            coeff=acb_mat([[l+(u-l)*v for v in nodes] for l,u in vals]+[[0]*16]*13)
            slope=acb_mat([[(u-l)/d]*16 for l,u in vals]+[[0]*16]*13)
            F=M*(f-V*coeff)
            gp=V*acb_mat(16,16,(S*slope).entries()[:256])
            G=M*(g-gp)
            c=[sum(R[i,0]*G[i,j]/(2*i+1) for i in range(17))/norm for j in range(16)]
            check(all(abs(v)<1000 for v in c))
            mean+=d*sum(w*v for w,v in zip(weights,c))/B.pi()
            terms.append((F,G,c,d))
        if not n%2:mean=Z(0)
        total=B(0)
        for F,G,c,d in terms:
            H=G-R*acb_mat([[v-mean for v in c]])
            total+=2*d*h*(sq(F)+sq(H))
        sizes.append(total.sqrt().upper())
        print(n,float(sizes[-1]),flush=True)
    check(sizes[0]<B(".000170" if i0 else ".000113"))
    check((2*sum(v*v for v in sizes[1:])).sqrt()<B(".000018" if i0 else ".000017"))
    return sizes


if __name__=="__main__":
    certify()
