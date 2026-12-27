"""Clamped mean first angular equation across twelve radial cells."""
from wide_data import data,B,Z,block,arb_mat,acb_mat,bern,evaluation,derivative,check
from floor_mean import basis,nodes,weights
from flint import arb_poly as P,ctx


def moments(raw,i0):
    x,t,_,core,_=raw
    H=x[i0+1]-x[i0]
    check(B(".01")<H<B(".065"))
    a=[B(i)/6 for i in range(7)]
    X=arb_mat([bern(u) for u in a])
    D=derivative(H)
    Y=[acb_mat(m*evaluation(x)[i0]) for m in (X,X*D,X*D*D)]
    out=[[B(0) for _ in a] for _ in range(5)]
    for j,(c,d) in enumerate(zip(t,t[1:])):
        check(B(".01")<d-c<B(".15"))
        T=[acb_mat(m.transpose()) for m in basis(t,j)[:3]]
        p,q=[],[]
        for n,row in enumerate(core):
            u=block(row,i0,j)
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


def fields(raw,i0):
    H,(L,A,Q,R,T)=moments(raw,i0)
    u=P([0,H])
    def exp(k):
        z=P([1])
        for j in range(18,0,-1):
            z=1+k*u*z*(B(1)/j)
        return z*(k*raw[0][i0]).exp()
    m=exp(-1)
    p,q=exp(1)-m,exp(1)+m-2
    L+=2*B.pi()
    A+=q*R+p*T
    Q-=(p*R+q*T)*B(".5")
    d=m*((L.derivative()*(1/H)-3*L)*B(".02")+Q-Q.derivative()*(1/H)+A)
    return H,d,R,T


def eye(n):
    return arb_mat([[int(i==j) for j in range(n)] for i in range(n)])


def cut(A,n=4):
    return arb_mat([[A[i,j] for j in range(n)] for i in range(n)])


def mag(A):
    return arb_mat(A.nrows(),A.ncols(),[abs(v).upper() for v in A.entries()])


def flow(parts,order=20):
    # derivative on [0,1] = sum parts[j] t^j
    mats=[eye(5)]
    for i in range(order):
        rhs=parts[0]*mats[i]
        for k in range(1,min(i+1,len(parts))):
            rhs+=parts[k]*mats[i-k]
        mats.append(rhs*(B(1)/(i+1)))
    W=arb_mat(5,5)
    err=arb_mat(5,5)
    for j,m in enumerate(parts):
        W+=mag(m)
        tail=arb_mat(5,5)
        for a in mats[max(0,order-j):]:
            tail+=mag(a)
        err+=mag(m)*tail
    check(max(sum(W[i,j] for j in range(5)).upper() for i in range(5))<B(".8"))
    Y=(eye(5)-W).inv()
    E=Y*err
    upper=max(v.upper() for v in E.entries())
    check(upper<B("1e-14"))
    rad=B(0,(upper+B("1e-18")).upper())
    delta=arb_mat([[rad]*5 for _ in range(5)])
    end=sum(mats[1:],mats[0])+delta
    return end,(mats,delta),cut(Y)


def sample(flow,init):
    mats,delta=flow
    whole=mats[-1]*init
    interval=B(".5",".5")
    for m in reversed(mats[:-1]):
        whole=m*init+whole*interval
    return whole+delta*init


def verify_bvp(cells=12,n=12):
    raw=data()
    k=B.pi()/50
    steps=[]
    total=[eye(5)]
    for i in range(cells):
        H,d,R,T=fields(raw,i)
        h=H/n
        for j in range(n):
            arg=P([B(j)/n,B(1)/n])
            r,t,y=R(arg),T(arg),(-B("1.31632751")-d)(arg)
            S=[]
            for l in range(max(len(r),len(t),len(y))):
                a,b,c=r[l]/k,t[l]/k,y[l]/k
                u=B(int(l==0))
                S.append(arb_mat([[0,u,0,0,0],[4*u-(a+b)/2,-a/2,u,0,0],
                         [-a-b,-b,0,u,c],[0]*5,[0]*5])*h)
            unit=B(".5",".5")
            check(abs(r(unit))<B("2.3") and abs(t(unit))<B("2.2"))
            end,whole,Y=flow(S)
            steps.append((whole,Y))
            total.append(end*total[-1])
    check(raw[0][cells]<B(".75"))
    final=total[-1]
    J=arb_mat([[0,0],[0,0],[1,0],[0,1]])
    U=arb_mat([[1,0,0,0],[0,1,0,0]])
    L=J*(U*cut(final)*J).inv()*U
    c=-L*arb_mat([[final[i,4]] for i in range(4)])
    init=arb_mat([[c[i,0]] for i in range(4)]+[[1]])
    center=[mag(sample(s[0],a*init)).entries() for a,s in zip(total,steps)]
    print("init",c)
    peaks=[max(row).upper() for row in zip(*center)]
    print("max",*[float(v) for v in peaks])
    for v,b in zip(peaks,(".0000027",".000131",".0178",".000168")):check(v<B(b))
    check(B(".0001671")<c[3,0]<B(".0001672"))
    P0=L*cut(final)
    left=[cut(a) for a in total[:-1]]
    right=[a.inv() for a in left]
    bounds=[B(0)]*4
    local=[[B(0)]*4 for _ in range(2)]
    for i,A in enumerate(left):
        for j,Bj in enumerate(right):
            for sign in ([0,1] if j==i else [int(j<i)]):
                G=A*(sign*eye(4)-P0)*Bj
                G=steps[i][1]*mag(G)*steps[j][1]
                for l in range(4):
                    if j<n:
                        for o in range(2):
                            local[o][l]=max(local[o][l],G[l,o+1].upper())
                    bounds[l]=max(bounds[l],(G[l,1]/2+G[l,2]).upper())
    print("gain",*[float(v) for v in bounds])
    for v,b in zip(bounds,(".071",".62","5.16","10.32")):check(v<B(b))
    for row,caps in zip(local,((".139","1.03","10.19","20.26"),(".007",".05","1.03","1.22"))):
        print("first cell",*[float(v) for v in row])
        for v,b in zip(row,caps):check(v<B(b))
    return c[3,0],bounds


def budget():
    d0,C=verify_bvp()
    k=B.pi()/50
    rho=B(".00103")
    w=B(".00096")*B(".007")
    small=B(".034")*B(".138")
    j=rho*rho+2*small*w+w*w+B("1e-15")
    skew=j*C[3]
    d=B("-1.31632751")+k*d0
    print("force",d,"radius",skew)
    check(d-skew>B("-1.31633") and d+skew<B("-1.31630"))
    F=B(".0000041")
    G=B(".000143")
    check(B(".0000027")+C[0]*j/k<F and B(".000131")+C[1]*j/k<G)
    check(B(".0178")+C[2]*j/k+4*F+
          (B("2.3")*(F+G)+B("2.2")*F+2*B(".000056"))/(2*k)<B(".024"))
    v=2*rho*B("3.5")+2*(small+w)*B(".00096")*12+2*B(".11")*B(".138")*w+B("1e-11")
    check(C[0]*v/k<B(".01") and C[1]*v/k<B(".09"))
    check(C[2]*v/k+B(".04")+(B(".23")+B(".022")+B(".4"))/(2*k)<7)
    check(B("16.2")*(B(".00001414")+B("5.11e-7")+B("2e-8")+B("4e-12")+
          B(2).sqrt()*B(".00015")*rho)+552*B(".0003")**2<B(".0003"))


if __name__=="__main__":
    budget()
