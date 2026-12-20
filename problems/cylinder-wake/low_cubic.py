"""Make a C1 bicubic stream function agreeing with all sampled velocities."""
import numpy as np
from scipy.sparse import diags,kron,eye,vstack
from scipy.sparse.linalg import splu
from low_fit import nodes,SCALE

def cubic(h):
    u,v=h[:,:,:,0,:]/SCALE,h[:,:,:,1,:]/SCALE
    x,y=14/99,8/49
    cross=(np.gradient(u,x,axis=2,edge_order=2)-np.gradient(v,y,axis=1,edge_order=2))/2
    X=-x*(v[:,:,1:]+v[:,:,:-1])/2
    Y=y*(u[:,1:]+u[:,:-1])/2
    # Cubic edge integral correction, fourth order inside.
    X+=x*x*np.diff(np.gradient(v,x,axis=2,edge_order=2),axis=2)/12
    Y-=y*y*np.diff(np.gradient(u,y,axis=1,edge_order=2),axis=1)/12
    diff=lambda n:diags([-1.,1.],[0,1],shape=(n-1,n))
    A=vstack([kron(eye(50),diff(100)),kron(diff(50),eye(100))],format='csc')[:,1:]
    rhs=np.concatenate([z.transpose(1,2,0,3).reshape(-1,26) for z in (X,Y)])
    sol=splu((A.T@A).tocsc()).solve(A.T@rhs)
    p=np.vstack([np.zeros((1,26)),sol]).reshape(50,100,13,2).transpose(2,0,1,3)
    return np.rint(p*SCALE*1000).astype('<i8'),np.rint(cross*SCALE).astype('<i8')

def discrepancy(h,p,c):
    u,v=h[:,:,:,0,:]/SCALE,h[:,:,:,1,:]/SCALE
    x,y=14/99,8/49
    fields=(p/(SCALE*1000),-x*v,y*u,x*y*c/SCALE)
    def basis(s):
        return np.array([[1-3*s*s+2*s**3,3*s*s-2*s**3],[s*(1-s)**2,s*s*(s-1)]]),np.array([[-6*s+6*s*s,6*s-6*s*s],[1-4*s+3*s*s,3*s*s-2*s]])
    q,w=np.polynomial.legendre.leggauss(4)
    total=np.zeros((49,99))
    for i in range(4):
        for j in range(4):
            r,s=(1+q[i])/2,(1+q[j])/2
            a,da=basis(r);b,db=basis(s)
            du,dv=0.,0.
            for k in (0,1):
                for l in (0,1):
                    sl=np.s_[:,l:l+49,k:k+99,:]
                    chi=abs(k-1+r)*abs(l-1+s)
                    du-=u[sl]*chi
                    dv-=v[sl]*chi
                    for m,F in enumerate(fields):
                        du+=F[sl]*(a[m%2,k]*db[m//2,l]/y)
                        dv-=F[sl]*(da[m%2,k]*b[m//2,l]/x)
            z=du**2+dv**2
            total+=x*y*w[i]*w[j]/4*(2*z.sum(axis=(0,3))-z[0].sum(axis=2))
    print('L2 difference quadrature (outer enclosure of test square cells, full)', np.sqrt(total[:,7:64].sum()),np.sqrt(total.sum()))

if __name__=='__main__':
    h=nodes()
    p,c=cubic(h)
    discrepancy(h,p,c)
