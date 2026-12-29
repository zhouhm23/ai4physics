"""Midpoint transfers precondition the boundary-value problem on 120 cells."""
from wide_transfer import (B, P, arb_mat, ctx, check, eye, data, fields, flow,
                           cut, mag, sample)


def midpoint(A):
    out=arb_mat(5,5,[v.mid() for v in A.entries()])
    check(all(abs(e)<B("1e-14") for e in (A-out).entries()))
    check(all(out[4,i]==int(i==4) for i in range(5)))
    return out


def verify(cells=120,n=12):
    from floor_mean import nodes,weights
    ctx.prec=288
    check(cells==120 and n==12)
    rule=[B.legendre_p_root(16,i,weight=True) for i in range(16)]
    nodes[:]=[(1+x)/2 for x,w in rule]
    weights[:]=[w/2 for x,w in rule]
    raw=data()
    k=B.pi()/50
    steps=[]
    total=[eye(5)]
    for i in range(cells):
        H,d,R,T=fields(raw,i)
        parts=n if i<22 else 6
        h=H/parts
        if i%10==0:print("cell",i,flush=True)
        for j in range(parts):
            arg=P([B(j)/parts,B(1)/parts])
            r,t,y=R(arg),T(arg),(-B("1.31632751")-d)(arg)
            S=[]
            for l in range(max(len(r),len(t),len(y))):
                a,b,c=r[l]/k,t[l]/k,y[l]/k
                u=B(int(l==0))
                S.append(arb_mat([[0,u,0,0,0],[4*u-(a+b)/2,-a/2,u,0,0],
                         [-a-b,-b,0,u,c],[0]*5,[0]*5])*h)
            unit=B(".5",".5")
            check(abs(r(unit))<B("2.5") and abs(t(unit))<B("2.2"))
            end,whole,Y=flow(S)
            steps.append((whole,Y))
            total.append(midpoint(end)*total[-1])
    check(B('3.22')<raw[0][cells]<B('3.23'))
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
    check(all(abs(v)<1 for a in total for v in (a*init).entries()[:4]))
    check(B("-5.974e-6")<c[3,0]<B("-5.973e-6"))
    for v,w in zip(peaks,(".0000054",".000134",".018")):
        check(v+B("1e-8")<B(w))
    count=len(steps)
    P0=L*cut(final)
    pos=[cut(a)*(eye(4)-P0) for a in total]
    neg=[cut(a)*P0 for a in total]
    right=[cut(a).inv() for a in total[1:]]
    bounds=[B(0)]*4
    local=[[B(0)]*4 for _ in range(2)]
    limit=B(0)
    for i in range(count+1):
        for j,Bj in enumerate(right):
            T=mag((pos[i] if i>j else neg[i])*Bj)
            limit=max(limit,max(T.entries()))
            for o in ([i,i-1] if i==j+1 and i<count else [min(i,count-1)]):
                G=steps[o][1]*T*steps[j][1]
                for l in range(4):
                    if j<2*n:
                        for k in range(2):
                            local[k][l]=max(local[k][l],G[l,k+1].upper())
                    bounds[l]=max(bounds[l],(G[l,1]/2+G[l,2]).upper())
    print("matrix",limit)
    check(count==852 and limit<27)
    contraction=27*count*4*B("1e-14")
    check(27*contraction/(1-contraction)<B("3e-8"))
    check(5*contraction/4/(1-contraction)<B("2e-9"))
    for row,caps in zip([bounds,*local],[(".355",".936","8.91","1.13"),
                        (".686","1.321","16.23","1.89"),(".078",".158","2",".188")]):
        for v,w in zip(row,caps):
            check(v+B(".000005")<B(w))
    print("gain",*[float(v) for v in bounds])
    for row in local:
        print("first two cells",*[float(v) for v in row])


if __name__=="__main__":
    verify()
