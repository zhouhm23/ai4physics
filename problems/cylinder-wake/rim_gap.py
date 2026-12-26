"""Rigorous distances on the common inner grid, modulo time translations."""
from gap import np, compare, B, check


def distance(R):
    first=f"moment{R}.npz"
    second=f"moment{R+12}.npz"
    with np.load(first) as f,np.load(second) as g,np.load("probe.npz") as old:
        x=f["x"]
        check(np.array_equal(x,g["x"]) and np.array_equal(x,old["x"]))
        check(np.array_equal(f["t"],old["t"]))
    mean,lo,hi=compare(first,second,x[[0,-1]],refine=12)
    print(R,mean,lo,hi)
    return mean,lo,hi


if __name__=="__main__":
    for r,a,b,c,d in [
        (24,".01398643254",".01398643255",".01885045873",".01885045874"),
        (36,".00505605581",".00505605582",".00830237450",".00830237451"),
        (48,".00207357188",".00207357189",".00407332237",".00407332238")]:
        m,l,h=distance(r)
        check(B(a)<m<B(b) and B(c)<l and h<B(d))
