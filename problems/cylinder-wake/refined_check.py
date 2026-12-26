"""Replay refined joint solve and export local Hermite data."""
from refined import Refined, np, sys
from joined_check import audit, samples


def export(g,a,path):
    jets=[]
    for n,f in enumerate(a):
        z=np.zeros((181,57),complex)
        z[2:,1:-1]=f[:g.g.size].reshape(179,55)
        if n%2:
            z[:,0]=z[:,1]
            z[:,-1]=z[:,-2]
        y=np.array([[X@z@T.T for T in samples(g.g.tg)] for X in samples(g.g.xg)])
        y[:,n%2,:,0]=0
        jets.append(y.real)
        if n:jets.append(y.imag)
    np.savez_compressed(path,x=g.g.xg[22:115],t=g.g.tg[:29],
                        jets=np.array(jets)[:,:,:,22:115,:29])


if __name__=="__main__":
    g=Refined(sys.argv[1],sys.argv[2])
    with np.load(sys.argv[3]) as f:
        w,a=f["w"].item(),f["a"]
        if not all(np.array_equal(f[key],z) for key,z in
                   zip(("x","t","shell"),(g.g.xg,g.g.tg,g.s.xg))):
            raise ValueError("grid")
    audit(g,w,a)
    print("phase",np.vdot(g.seed[1],a[1]-g.seed[1]).imag)
    export(g,a,sys.argv[4])
