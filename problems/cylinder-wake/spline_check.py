"""Floating point weak-form checks on nested grids and omitted frequencies."""
from spline import np, log, sys, BSpline, Weak, splu, diags


def refine(grid):
    knot=np.r_[[grid[0]]*3,grid,[grid[-1]]*3]
    b=BSpline(knot,np.eye(len(grid)+2),3)
    for p in (grid[1:]+grid[:-1])/2:
        b=b.insert_knot(p)
    return b.c


def embed(grid,a):
    N,M,R=grid.shape
    x=refine(grid.xg)
    t=refine(grid.tg)
    data=np.zeros((len(a),(2*N+1)*(2*M+1)),complex)
    for n,f in enumerate(a):
        z=np.zeros((N+3,M+3),complex)
        z[2:,1:-1]=f.reshape(N+1,M+1)
        if n%2:
            z[:,0]=z[:,1]
            z[:,-1]=z[:,-2]
        data[n]=(x@z@t.T)[2:,1:-1].ravel()
    return data


def signed(f,n):
    return f[n] if n>=0 else f[-n].conjugate()


def independent(grid,w,a):
    # Direct convolution rather than pseudospectral time products.
    p,t,l=grid.fields(a,True)
    H=len(a)-1
    h,g,hg,gg=grid.rim(a)
    res=np.zeros((2*H+1,grid.size),complex)
    for n in range(2*H+1):
        P,T,L=grid.test[n%2]
        x,y=np.zeros((2,len(grid.mass)),complex)
        for j in range(n-H,H+1):
            x+=signed(l,n-j)*signed(t,j)
            y-=signed(l,n-j)*signed(p,j)
        res[n]=P.T@(grid.wt*x)+T.T@(grid.wt*y)
        if n<=H:
            res[n]+=.02*(L.T@(grid.wt*l[n]))+1j*n*w*(
                    P.T@(grid.mass*p[n])+T.T@(grid.mass*t[n]))
        X,Y=grid.edge[n%2][:2]
        normal=sum(signed(h,j)*signed(h,n-j)+signed(g,j)*signed(g,n-j)
                   for j in range(n-H,H+1))*.5*grid.ew
        res[n]+=Y.T@normal
        if n<=H:
            p0=h[n]-(0 if n else grid.inlet[0])
            t0=g[n]-(0 if n else grid.inlet[1])
            res[n]+=X.T@(grid.robin*p0-.02*grid.ew*(gg[n]+h[n]))
            res[n]+=Y.T@(grid.robin*t0+.02*grid.ew*(hg[n]-g[n]))
    diss=.02*np.sum(grid.wt*(abs(l[0])**2+2*np.sum(abs(l[1:])**2,axis=0)))
    return res,diss


def measure(grid,res,w):
    # Dual norm in the sampled test space, metric grad^2+|n|*L2^2.
    values=[]
    for n,b in enumerate(res):
        X,T,L=grid.test[n%2]
        # Restrict to tests with zero velocity trace at the outer edge.
        from scipy.sparse import hstack,csr_matrix
        end=grid.size-2*(grid.shape[1]+1)
        if n%2:
            def extra(d):
                v=-d.sum(axis=1).A1
                v[np.repeat(grid.x>=grid.xg[2],len(grid.t))]=0
                return csr_matrix(v[:,None])
            X,T,L=(hstack([d[:,:end],extra(d)],format='csr')
                   for d in (X,T,L))
            b=np.r_[b[:end],-b.sum()]
        else:
            X,T,L=(d[:,:end] for d in (X,T,L))
            b=b[:end]
        gram=L.T@diags(grid.wt)@L
        if n:gram+=abs(n)*(X.T@diags(grid.mass)@X+T.T@diags(grid.mass)@T)
        lu=splu(gram.tocsc())
        total=sum(t@lu.solve(t) for t in (b.real,b.imag))
        values.append(np.sqrt(total))
    return np.array(values)



def reactions(grid,w,a,cut):
    p,t,l=grid.fields(a,True)
    x=grid.x[:,None]
    angle=grid.t
    r=np.exp(x)
    z=np.minimum(x/cut,1)
    b=1-z**3*(10-15*z+6*z*z)
    d=-30*z**2*(1-z)**2/cut
    e=-60*z*(1-z)*(1-2*z)/cut**2
    out=[]
    for n in range(2):
        s,c=np.sin(angle-n*np.pi/2),np.cos(angle-n*np.pi/2)
        P=(r*(b+d)*s).ravel()
        T=(r*b*c).ravel()
        L=(r*(2*d+e)*s).ravel()
        value=1j*w*n*((p[n]*P+t[n]*T)@grid.mass)+.02*(l[n]*L)@grid.wt
        H=len(a)-1
        for j in range(n-H,H+1):
            value+=(signed(l,n-j)*(signed(t,j)*P-signed(p,j)*T))@grid.wt
        out.append(value)
    return out[0].real,abs(out[1])

def scan(params,w,a):
    N,M,R,H,q,stretch=params
    g=Weak(*params)
    res,diss=independent(g,w,a)
    print("St, enstrophy times viscosity inside R",w/np.pi,diss)
    print("Retained Euclidean, omitted",np.linalg.norm(res[:H+1]),np.linalg.norm(res[H+1:]))
    if abs(res[:H+1]).max()>1e-8 or abs(a[1]).max()<1e-3:
        raise ArithmeticError("invalid discrete solution")
    print("Dual norms by mode",measure(g,res,w))
    aa=embed(g,a)
    del g
    g=Weak(2*N,2*M,R,H,q,stretch,nested=True)
    res,diss=independent(g,w,aa)
    for d in [.5,.8,1.2]:
        print("Test extent, horizontal mean, first vertical modulus", d, *reactions(g,w,aa,d))
    print("Doubled mesh, enstrophy times viscosity inside R",diss)
    print("Dual norms by mode",measure(g,res,w))


if __name__=="__main__":
    with np.load(sys.argv[1]) as archive:
        scan(tuple(archive['params']),archive['w'].item(),archive['a'])
