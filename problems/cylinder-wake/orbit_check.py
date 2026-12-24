"""Direct convolution check of the finite harmonic balance equations."""
from orbit_hb import Grid, Orbit,np,sys
from hashlib import sha256
from pathlib import Path

def check(path):
    print('file hash',sha256(Path(path).read_bytes()).hexdigest())
    with np.load(path,allow_pickle=False) as f:
        N,M,R,w=(f[k].item() for k in ['N','M','R','w'])
        u=f['u']
        x=f['x']
    H=len(x)-1
    g=Grid(N,M,R)
    obj=Orbit(g,R,H,u)
    print('N M R H St',N,M,R,H,w/(2*np.pi))
    print('steady residual',abs(g.system(u,100)[1]).max())
    # Positive Fourier coefficients of T psi, Y Z, T Z, X psi.
    z=[]
    for j,b in enumerate(x):
        p,q=np.split(b,2)
        T=g.ops[j%2][0]
        z.append(np.stack((T@p,g.Y@q,T@q,g.X@p)))
    A=np.array(z)
    def at(i):
        return A[i] if i>=0 else np.conj(A[-i])
    errors=[]
    omitted=[]
    for n in range(2*H+1):
        mat,weights=obj.ops[n%2]
        r=np.zeros_like(u,dtype=complex)
        for j in range(n-H,H+1):
            left=at(j)
            right=at(n-j)
            r[g.n:]+=left[0]*right[1]-left[2]*right[3]
        r[g.n:]*=weights[g.n:]/g.r**2
        if n<=H:
            err=r+mat@x[n]+(1j*w*n)*weights*x[n]
            errors.append(abs(err).max())
        else:
            omitted.append(abs(r).max())
    print('psi Fourier peaks',abs(x[:,:g.n]).max(axis=1))
    print('retained max component',max(errors))
    print('omitted max by harmonic',np.array(omitted))
    if not (w>0 and abs(x[0].imag).max()==0 and np.isfinite(x).all() and abs(x[1,:g.n]).max()>.01):
        raise ArithmeticError('missing fundamental or invalid mean')
if __name__=='__main__':
    for path in sys.argv[1:]:
        check(path)
