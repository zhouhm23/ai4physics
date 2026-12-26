"""Local two-test certificate for joined480."""
from dual_probe import norm_bound
from pair_bound import np, B, check, integral


def run():
    archive="joined480.npz"
    with np.load(archive) as f:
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
        A=(norm_bound(x,t,f["mass"],1)+first[3]**2/4).sqrt()
        E=(norm_bound(x,t,f["defect"],2)+second[3]**2/4).sqrt()
    check(A<B(".30") and E<B(".79"))
    m,f,D,N,C=first
    check(m.real>B(".999"))
    s=f.imag/m.real
    for radius,cost,lo,hi in [
            ("0",".00016",None,None),
            (".000175",".000001",None,None),
            (".0001765","0",None,None),
            (".01",".000001",".1633",".1640"),
            (".001","0",".1636492",".1637053"),
            (".044","0",".1623863",".1649682")]:
        r=B(radius)
        check(m.real>N*r)
        ybound=B(cost)
        h=(r*(D+C*r+N*abs(s-B(".514")))+A*ybound)/(m.real-N*r)
        if radius==".01":check(abs(s-B(".514"))+h<B(".002"))
        if lo is None:
            u,v,d,n,c=second
            check(abs(v.real+s*u.imag)-h*abs(u.imag)>E*ybound+r*(d+c*r+n*(abs(s-B(".514"))+h)))
        else:
            check(B(lo)<(s-h)/B.pi() and (s+h)/B.pi()<B(hi))
        print(radius,cost,(s-h)/B.pi(),(s+h)/B.pi())


if __name__=="__main__":
    run()
