"""Verify a time-extended trial against the full retained annulus equations."""
from refined_check import Refined, audit, export, np, sys


def replay(trace,original,seed,target,archive):
    with np.load(target) as data:
        w,a=data["w"].item(),data["a"]
        g=Refined(trace,original,len(a)-1)
        with np.load(seed) as old:
            for key,z in zip(("x","t","shell"),(g.g.xg,g.g.tg,g.s.xg)):
                if not np.array_equal(data[key],z) or not np.array_equal(old[key],z):
                    raise ValueError("inconsistent grids")
            v=old["a"][1]
            phase=abs(np.vdot(v,a[1]-v).imag)/np.linalg.norm(v)
    print("normalized phase",phase)
    if not phase<1e-9:raise ArithmeticError("phase")
    audit(g,w,a)
    export(g,a,archive)


if __name__=="__main__":
    replay(*sys.argv[1:])
