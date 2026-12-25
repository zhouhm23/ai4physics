"""Export the local phase-aligned spline velocity by its nodal stream jets."""
from spline import Weak, BSpline, np, sys


def samples(x):
    b=BSpline(np.r_[[x[0]]*3,x,[x[-1]]*3],np.eye(len(x)+2),3)
    return b(x),b(x,1)


def export(source,target):
    f=np.load(source)
    N,M,R,H,q,stretch=f['params']
    if (N,M,R,H,q,stretch)!=(72,40,24,6,4,8):raise ValueError()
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
    np.savez_compressed(target,x=x[22:69],t=t[:15],jets=np.array(jets)[:,:,:,22:69,:15])


if __name__=="__main__":
    export(*sys.argv[1:])
