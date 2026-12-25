"""Export the local phase-aligned spline velocity by its nodal stream jets."""
from spline import Weak, BSpline, np, sys


def samples(x):
    b=BSpline(np.r_[[x[0]]*3,x,[x[-1]]*3],np.eye(len(x)+2),3)
    return b(x),b(x,1)


def export(source,target):
    f=np.load(source)
    N,M,R,H,q,stretch=f['params']
    if (N,M,H,q,stretch)!=(72,40,6,4,8) or R not in (24,36):raise ValueError()
    cut=slice(22,69) if R==24 else slice(16,56)
    g=Weak(N,M,R,H,q,stretch)
    x,t=g.xg,g.tg
    jets=[]
    for n,a in enumerate(f['a']):
        z=np.zeros((N+3,M+3),complex)
        z[2:,1:-1]=a[:-1].reshape(N+1,M+1)
        if n%2:
            z[:,0]=z[:,1]
            z[:,-1]=z[:,-2]
        y=np.array([[X@z@T.T for T in samples(t)] for X in samples(x)])
        y[:,n%2,:,0]=0
        jets.append(y.real)
        if n:jets.append(y.imag)
    np.savez_compressed(target,x=x[cut],t=t[:15],jets=np.array(jets)[:,:,:,cut,:15])


if __name__=="__main__":
    export(*sys.argv[1:])
