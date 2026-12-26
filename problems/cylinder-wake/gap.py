"""Velocity gap of the two matched centers, with time translation."""
from probe_bound import B, Z, I, arb_mat, np, check, modes, square

rule=[B.legendre_p_root(4,j,weight=True) for j in range(4)]


def matrices(x,y,a,b):
    h=y-x
    rows=[]
    for r,_ in rule:
        z=(a+(1+r)*(b-a)/2-x)/h
        v=1-z
        rows.append(([v*v*(1+2*z),z*v*v*h,z*z*(1+2*v),-z*z*v*h],
                     [-6*z*v/h,v*(1-3*z),6*z*v/h,z*(3*z-2)]))
    return [arb_mat([row[j] for row in rows]) for j in (0,1)]


def values(data,i,j,A,D,C,F):
    p,q=[],[]
    for f in data:
        mat=arb_mat([[B(float(f[k%2,l%2,i+k//2,j+l//2])) for l in range(4)] for k in range(4)])
        p.append((D*mat*C.transpose()).entries())
        q.append((A*mat*F.transpose()).entries())
    return zip(*p),zip(*q)


def compare(first,second,window,refine=0):
    with np.load(first) as a,np.load(second) as b:
        angles=[a["t"],b["t"]]
        check(angles[0][-1]==angles[1][-1])
        X,Y=a["x"],b["x"]
        data=[a["jets"],b["jets"]]
        t=np.unique(np.concatenate(angles))
    start,stop=window
    check(max(X[0],Y[0])<=start<stop<=min(X[-1],Y[-1]))
    check(np.all(np.diff(X)>0) and np.all(np.diff(Y)>0))
    check(t[0]==0 and all(l<r for l,r in zip(t,t[1:])))
    for d,x,g in zip(data,[X,Y],angles):
        check(g[0]==0 and np.all(np.diff(g)>0))
        check(d.shape==(13,2,2,len(x),len(g)))
        for k,f in enumerate(d):
            check(not f[:,((k+1)//2)%2,:,0].any())
    grid=np.unique(np.r_[start,stop,X[(X>start)&(X<stop)],Y[(Y>start)&(Y<stop)]])
    mean=B(0)
    base=B(0)
    c=[Z(0) for n in range(7)]
    for left,right in zip(grid,grid[1:]):
        a,b=B(float(left)),B(float(right))
        pairs=[]
        for x in (X,Y):
            i=np.searchsorted(x,left,side="right")-1
            check(x[i]<=left<right<=x[i+1])
            pairs.append((i,matrices(B(float(x[i])),B(float(x[i+1])),a,b)))
        for low,high in zip(t,t[1:]):
            l,r=B(float(low)),B(float(high))
            fields=[]
            for z,(i,pair),g in zip(data,pairs,angles):
                j=np.searchsorted(g,low,side="right")-1
                check(g[j]<=low<high<=g[j+1])
                C,F=matrices(B(float(g[j])),B(float(g[j+1])),l,r)
                fields.append(values(z,i,j,*pair,C,F))
            d,e=fields
            for _,wx in rule:
                for _,wt in rule:
                    weight=(b-a)*(r-l)*wx*wt/2
                    for u,v in zip(d,e):
                        p=modes(next(u))
                        q=modes(next(v))
                        mean+=weight*square(p[0]-q[0])
                        for n in range(1,7):
                            base+=2*weight*(square(p[n])+square(q[n]))
                            c[n]+=2*weight*p[n].conjugate()*q[n]
    size=16384
    step=2*B.pi()/size
    def energy(k):
        z=(I*k*step).exp()
        f=c[6]
        for a in c[5::-1]:
            f=f*z+a
        return mean+base-2*f.real
    vals=[energy(k) for k in range(size)]
    bound=2*sum(n*n*abs(a) for n,a in enumerate(c))
    lo=min(y.lower() for y in vals)-bound*step**2/8
    hi=min(y.upper() for y in vals)
    if refine:
        cells=[(j,vals[j],vals[(j+1)%size]) for j in range(size)]
        for level in range(refine):
            keep=[]
            for j,l,r in cells:
                if min(l.lower(),r.lower())-bound*step**2/8>hi:
                    continue
                mid=energy(B(2*j+1)/2)
                hi=min(hi,mid.upper())
                keep.extend([(2*j,l,mid),(2*j+1,mid,r)])
            cells=keep
            step/=2
        lo=min(min(l.lower(),r.lower()) for _,l,r in cells)-bound*step**2/8
    return mean.sqrt(),lo.sqrt(),hi.sqrt()


def gap():
    with np.load("probe.npz") as a:
        window=a["x"][[0,-1]]
    mean,lo,hi=compare("probe.npz","outer_probe.npz",window)
    check(B('.19438385')<mean<B('.19438387'))
    check(lo>B('.2198009') and hi<B('.2198024'))
    print("Mean gap and phase-minimized gap bounds",mean,lo,hi)


if __name__=="__main__":
    gap()
