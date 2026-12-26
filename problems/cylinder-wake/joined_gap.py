"""Local comparison of the joined annulus archives."""
from gap import compare, np, B, check


if __name__=="__main__":
    with np.load("angular60.npz") as f:
        x,t=f["x"],f["t"]
    for a,b,m,d in [
        ("angular60","joined120",".00820591",".01031733"),
        ("joined120","joined240",".00054267",".00082672"),
        ("joined240","joined480",".00109117",".00128534")]:
        with np.load(b+".npz") as f:
            check(np.array_equal(x,f["x"]) and np.array_equal(t,f["t"]))
        u,l,h=compare(a+".npz",b+".npz",x[[0,-1]],refine=12)
        print(a,b,u,l,h)
        check(B(m)<u<B(m)+B("1e-8") and B(d)<l and h<B(d)+B("1e-8"))
