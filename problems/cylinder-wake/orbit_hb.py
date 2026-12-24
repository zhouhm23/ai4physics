from steady import Grid,np,splu,log,sys,diags,LinearOperator
from scipy.optimize import minimize_scalar
from scipy.sparse.linalg import gmres

def seed(g,path,dt,H):
    f=np.load(path)
    hist,u=f["hist"],f["u"]
    vals=hist[:,1,np.argmin(abs(g.r-1.5)+np.tile(g.t,g.N+1))]
    t=np.arange(len(vals))*dt
    def fit(w):
        D=np.exp(np.outer(1j*w*t,np.arange(-9,10,2)))
        return np.linalg.norm(D@np.linalg.lstsq(D,vals,rcond=None)[0]-vals)
    wc=min(np.arange(.6,1.24,.01),key=fit)
    w=minimize_scalar(fit,bounds=(wc-.02,wc+.02),method="bounded",options={"xatol":1.e-14}).x
    log("seed",w/2/np.pi,fit(w))
    x=np.empty((H+1,len(u)),complex)
    for j in range(2):
        idx=np.arange(H+1)[j::2]
        orders=np.r_[-idx[idx>0],idx]
        F=np.linalg.pinv(np.exp(np.outer(1j*w*t,orders)))
        x[j::2]=F[-len(idx):]@hist[:,j]
    x[0]=x[0].real
    return w,x,u

class Orbit:
    def __init__(self,g,R,H,u):
        self.g=g
        self.H=H
        self.R,self.u=R,u
        self.ops=[]
        for k in [0,1]:
            J,_,w=g.system(u,100,bool(k))
            if not k: w[g.ends+g.n]=0
            if k:
                J=J.tolil()
                for j in g.outer[1:]:
                    J[j,:g.n]=J[j,:g.n]-g.X[g.outer[0]]
                J=J.tocsc()
            J=J+diags(w*np.tile(np.maximum((g.r-.6*R)/(.4*R),0)**2*2,2))
            self.ops.append((J,w))
        self.h=np.arange(H+1)
        self.nt=3*H+2
        self.mask=np.array([self.ops[j%2][1][g.n:]/g.r**2 for j in self.h])
    def products(self,x):
        g=self.g
        X=x.T
        p,z=X[:g.n],X[g.n:]
        A=np.empty_like(X)
        for j in [0,1]:
            A[:g.n,j::2]=g.ops[j][0]@p[:,j::2]
            A[g.n:,j::2]=g.ops[j][0]@z[:,j::2]
        q=np.stack([A[:g.n],A[g.n:],g.Y@z,g.X@p])
        return np.fft.irfft(q,n=self.nt,norm="forward")
    def bilinear(self,a,b):
        return np.fft.rfft(a[0]*b[2]-a[1]*b[3],norm="forward")[:,:self.H+1].T
    def residual(self,w,x):
        g=self.g
        f=np.zeros_like(x)
        for j,(J,m) in enumerate(self.ops):
            f[j::2]=(J@x[j::2].T).T+(1j*w*self.h[j::2,None]*m)*x[j::2]
        y=self.products(x)
        f[:,g.n:]+=self.bilinear(y,y)*self.mask
        return f
    def solve(self,w,x):
        g=self.g
        log("LU", self.H)
        base=x[0].real.copy()
        mats=Orbit(g,self.R,self.H,self.u+base).ops
        lu=[splu(mats[j%2][0]+diags(1j*w*j*mats[j%2][1])) for j in self.h]
        w0=w
        def inv(y):
            return np.array([A.solve(d) for A,d in zip(lu,y)])
        def pack(x,s):
            return np.r_[x[0].real,x[1:].ravel().view(float),s]
        def unpack(x):
            return np.vstack((x[:2*g.n],x[2*g.n:-1].view(complex).reshape(-1,2*g.n))),x[-1]
        phase=x[1]/np.linalg.norm(x[1])
        mass=np.array([self.ops[j%2][1] for j in self.h])*(1j*self.h[:,None])
        for it in range(6):
            f=self.residual(w,x)
            log("iteration",it,w/(2*np.pi),"res",abs(f).max(),np.linalg.norm(f))
            if abs(f).max()<1e-9:break
            xx=x.copy()
            xx[0]-=base
            y=self.products(xx)
            def jac(b):
                d,s=unpack(b)
                v=self.products(d)
                z=mass*((w-w0)*d+s*x)
                z[:,g.n:]+=(self.bilinear(y,v)+self.bilinear(v,y))*self.mask
                return pack(d+inv(z),np.vdot(phase,d[1]).imag)
            r=pack(-inv(f),0.)
            L=LinearOperator((len(r),len(r)),matvec=jac,dtype=float)
            hist=[]
            out,flag=gmres(L,r,restart=125,maxiter=1,rtol=1e-6,callback=hist.append,callback_type="pr_norm")
            d,s=unpack(out)
            log("gmres",len(hist),hist[-1],np.linalg.norm(d),s)
            if flag: raise ArithmeticError("GMRES failed")
            x+=d
            w+=s
        if abs(self.residual(w,x)).max()>=1e-9: raise ArithmeticError("Newton failed")
        return w,x

if __name__=="__main__":
    N,M,R=map(int,sys.argv[1:4])
    dt,H=float(sys.argv[4]),int(sys.argv[5])
    g=Grid(N,M,R)
    w,x,u=seed(g,sys.argv[6],dt,H)
    obj=Orbit(g,R,H,u)
    w,x=obj.solve(w,x)
    log("peaks",abs(x[:,:g.n]).max(axis=1))
    if len(sys.argv)>7:
        np.savez(sys.argv[7],x=x,u=u,w=w,N=N,M=M,R=R)
