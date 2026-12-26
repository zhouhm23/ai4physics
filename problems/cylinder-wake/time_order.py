"""Extend the time series of a radially refined seed by zero before Newton."""
from refined import Refined, np, sys


def run(trace,original,seed,target,H):
    if H not in (7,8):raise ValueError("expected H=7 or 8")
    g=Refined(trace,original,H)
    with np.load(seed) as f:
        for key,z in zip(("x","t","shell"),(g.g.xg,g.g.tg,g.s.xg)):
            if not np.array_equal(f[key],z):raise ValueError("grid")
        coef=f["a"]
        a=np.zeros((H+1,g.size),complex)
        a[:len(coef)]=coef
        w=f["w"].item()
    w,a=g.solve(w,a)
    np.savez(target,x=g.g.xg,t=g.g.tg,w=w,a=a,shell=g.s.xg)


if __name__=="__main__":
    run(*sys.argv[1:5],int(sys.argv[5]))
