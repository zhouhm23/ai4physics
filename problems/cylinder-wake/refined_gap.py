"""Window error test after bisection of the radial grid."""
from pair_bound import integral
from gap import np, B, check, compare


if __name__=="__main__":
    with np.load("refined480.npz") as f,np.load("joined480.npz") as g:
        x,t,y=f["x"],f["t"],f["jets"]
        check(np.array_equal(x[::2],g["x"]) and np.array_equal(t,g["t"]))
        check(np.array_equal(x[1::2],(g["x"][:-1]+g["x"][1:])/2))
    m,l,h=compare("joined480.npz","refined480.npz",x[[0,-1]],refine=12)
    print(m,l,h)
    check(B(".00018189057")<m<B(".00018189058"))
    check(B(".00298450514")<l and h<B(".00298450516"))
    x,t=[list(map(B,map(float,v))) for v in (x,t)]
    check(len(x)==93 and len(t)==29 and t[0]==0 and t[-1]<1)
    check(x[0].exp()>3 and x[-1].exp()<23)
    check(y.shape==(13,2,2,93,29) and abs(y).max()<100)
    for k,v in enumerate(y):
        check(not v[:,((k+1)//2)%2,:,0].any())
    for grid in (x,t):
        check(all(B(".01")<r-l<B(".06") for l,r in zip(grid,grid[1:])))
    with np.load("probe_pair.npz") as f:
        M,F,D,N,C=integral(x,t,y,f["defect"],1)
    residual=F.real+B(".163677101176046")*B.pi()*M.imag
    check(abs(residual)<B("2e-12"))
    print("defect",residual)
