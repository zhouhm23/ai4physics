"""Exploratory finite-annulus streamfunction harmonic balance. Radius units."""
from steady import np, log, sys, splu, LinearOperator
from scipy.interpolate import BSpline, RectBivariateSpline
from scipy.sparse import kron, csr_matrix, diags
from scipy.sparse.linalg import gmres
from numpy.polynomial.legendre import leggauss


def basis(grid,q):
    knots=np.r_[[grid[0]]*3,grid,[grid[-1]]*3]
    B=BSpline(knots,np.eye(len(grid)+2),3)
    u,w=leggauss(q)
    h=np.diff(grid)[:,None]/2
    z=(grid[:-1,None]+h*(1+u)).ravel()
    return z,(h*w).ravel(),[csr_matrix(B(z,j)) for j in range(3)]


def step(x,start,end):
    h=end-start
    z=np.clip((x-start)/h,0,1)
    return z**3*(10-15*z+6*z*z),30*z**2*(1-z)**2/h,60*z*(1-z)*(1-2*z)/h**2


def profiles(x,t):
    r=np.exp(x)
    s,c=np.sin(t),np.cos(t)
    return (r-1/r)*s,(r-2+1/r)*c,2*s+0*r


class Weak:
    max_radius=36
    max_order=8

    def __init__(self,N,M,R,H,q=4,stretch=0,nested=False):
        if not (1<=H<=self.max_order and 12<=R<=self.max_radius and N>=12 and M>=8 and q>=4 and 0<=stretch<=20):
            raise ValueError("parameters outside supported seed/grid range")
        self.H=H
        self.shape=(N,M,R)
        self.tg=self.angular_grid(M)
        if nested:
            self.tg[1::2]=(self.tg[:-1:2]+self.tg[2::2])/2
        self.xg=self.radial_grid(N,R,stretch,nested)
        x,wx,A=basis(self.xg,q)
        t,wt,B=basis(self.tg,q)
        self.x,self.t=x,t
        self.mass=(2*wx[:,None]*wt).ravel()
        self.wt=self.mass*np.repeat(np.exp(-2*x),len(t))
        self.base=profiles(np.repeat(x,len(t)),np.tile(t,len(x)))
        self.trial=[]
        self.test=[]
        self.size=(N+1)*(M+1)
        self.edge=[]
        self.ew=2*wt/R**2
        self.robin=2*wt/R*4*np.maximum(-np.cos(t),0)
        self.inlet=(R*np.sin(t),R*np.cos(t))
        self.far=profiles(np.log(R),t)[:2]
        self.edge0=[(R-1/R)*np.cos(t),-(R-2+1/R)*np.sin(t)]
        for parity in range(2):
            def radial(i,j):
                T=B[j][:,1:-1].tolil()
                if parity:
                    T[:,0]+=B[j][:,0]
                    T[:,-1]+=B[j][:,-1]
                return kron(A[i][:,2:],T.tocsr(),format='csr')
            self.trial.append((radial(1,0),radial(0,1),radial(2,0)+radial(0,2)))
            self.test.append(self.trial[-1])
            old=A
            eye=np.eye(N+1)
            A=[csr_matrix(np.r_[0,0,r][None,:]) for r in
               (eye[-1],3*(eye[-1]-eye[-2])/(self.xg[-1]-self.xg[-2]))]
            self.edge.append((radial(1,0),radial(0,1),radial(1,1),radial(0,2)))
            A=old
        self.lin=[]
        for i in range(2):
            P,Q,L=self.test[i]
            p,q,l=self.trial[i]
            X,T,XT,TT=self.edge[i]
            D=T.T@diags(self.ew)@(XT-T)-X.T@diags(self.ew)@(TT+X)
            self.lin.append((.02*(L.T@diags(self.wt)@l+D)+X.T@diags(self.robin)@X+T.T@diags(self.robin)@T,
                             P.T@diags(self.mass)@p+Q.T@diags(self.mass)@q))

    @staticmethod
    def angular_grid(M):
        g=np.linspace(0,np.pi,M+1)
        return g-.68*np.sin(g)

    @staticmethod
    def radial_grid(N,R,stretch,nested=False):
        xg=np.linspace(0,np.log(R),N+1)
        alpha=stretch/100
        target=np.linspace(0,np.log(R)+alpha*(R-1),N+1)
        for _ in range(8):
            xg-=(xg+alpha*np.expm1(xg)-target)/(1+alpha*np.exp(xg))
        if nested:
            xg[1::2]=(xg[:-1:2]+xg[2::2])/2
        return xg

    def fields(self,a,base=False):
        result=[np.empty((len(a),len(self.mass)),complex) for _ in range(3)]
        for j in range(2):
            for r,m in zip(result,self.trial[j]):
                r[j::2]=(m@a[j::2].T).T
        if base:
            for r,b in zip(result,self.base):
                r[0]+=b
        return result

    def seed(self):
        archive=np.load("orbit80.npz")
        a=2*archive['x'][:self.H+1,:5589].copy()
        a[0]+=2*archive['u'][:5589]
        a=a.reshape(-1,81,69)
        s=np.linspace(0,np.pi,69)
        g=s-.68*np.sin(s)
        x,t=self.x,self.t
        R=np.exp(x[:,None])
        original=np.linspace(0,np.log(36),81)
        # Fade the archived perturbations only for the initial guess.
        c,dc,_=step(x[:,None],.72*self.xg[-1],self.xg[-1])
        psi=np.zeros((len(a),self.size),complex)
        for j,f in enumerate(a):
            def interp(y,i,k):
                return RectBivariateSpline(original,g,y)(x,t,dx=i,dy=k)
            def jet(i,k):
                return interp(f.real,i,k)+1j*interp(f.imag,i,k)
            p=jet(1,0)
            l=jet(0,1)
            y=jet(0,0)
            if j==0:
                p-=R*np.sin(t)
                l-=R*np.cos(t)
                y-=R*np.sin(t)
            p=((1-c)*p-dc*y).ravel()
            l=((1-c)*l).ravel()
            P,Q,_=self.trial[j%2]
            if j==0:
                p+=np.repeat(R[:,0],len(t))*np.tile(np.sin(t),len(x))-self.base[0]
                l+=np.repeat(R[:,0],len(t))*np.tile(np.cos(t),len(x))-self.base[1]
            rhs=P.T@(p*self.mass)+Q.T@(l*self.mass)
            mass=P.T@diags(self.mass)@P+Q.T@diags(self.mass)@Q
            psi[j]=splu(mass.astype(complex).tocsc()).solve(rhs)
        return archive['w'].item()/2,psi

    def rim(self,a):
        fields=[np.empty((len(a),len(self.t)),complex) for _ in range(4)]
        for i in range(2):
            for z,m in zip(fields,self.edge[i]):
                z[i::2]=(m@a[i::2].T).T
        for z,m in zip(fields,list(self.far)+self.edge0):
            z[0]+=m
        return fields

    def residual(self,w,a):
        H=self.H
        p,q,l=self.fields(a,True)
        def mul(x,y):
            N=3*H+1
            def wave(z):
                return np.fft.irfft(z,n=N,axis=0,norm="forward")
            return np.fft.rfft(wave(x)*wave(y),axis=0,norm="forward")[:H+1]
        x,y=mul(q,l),mul(p,l)
        h,g,hg,gg=self.rim(a)
        normal=(mul(h,h)+mul(g,g))/2+.02*(hg-g)
        tang=-.02*(gg+h)
        out=np.zeros_like(a)
        for i in range(2):
            P,Q,L=self.test[i]
            out[i::2]=(P.T@(x[i::2]*self.wt).T-Q.T@(y[i::2]*self.wt).T+
                       .02*L.T@(l[i::2]*self.wt).T).T
            out[i::2]+=1j*w*np.arange(i,H+1,2)[:,None]*(self.lin[i][1]@a[i::2].T).T
            X,T,_,_=self.edge[i]
            out[i::2]+=(X.T@(tang[i::2]*self.ew).T+T.T@(normal[i::2]*self.ew).T).T
            h0,r0=h[i::2].copy(),g[i::2].copy()
            if not i:
                h0[0]-=self.inlet[0]
                r0[0]-=self.inlet[1]
            out[i::2]+=(X.T@(h0*self.robin).T+T.T@(r0*self.robin).T).T
        return out

    def border(self,n,w):
        return None

    def jac(self,w,a):
        H=self.H
        px,pt,lap=self.fields(a,True)
        h,g,_,_=self.rim(a)
        ops=[]
        for k in range(H+1):
            row=[]
            for j in range(2):
                P,Q,_=self.test[(j+k)%2]
                p,q,l=self.trial[j]
                def mul(x,y,z):
                    return x.T@(z.multiply((y*self.wt)[:,None]).tocsr())
                D=mul(P,pt[k],l)-mul(Q,px[k],l)+mul(P,lap[k],q)-mul(Q,lap[k],p)
                X,T=self.edge[(j+k)%2][:2]
                B,C=self.edge[j][:2]
                D+=T.T@(diags(self.ew*h[k])@B+diags(self.ew*g[k])@C)
                if k==0:
                    D+=self.lin[j][0]
                row.append(D.tocsr())
            ops.append(row)
        lu=[]
        freq=[]
        for n in range(H+1):
            m=1j*n*self.lin[n%2][1]
            f=m@a[n]
            J=ops[0][n%2]+w*m
            border=self.border(n,w)
            if border is not None:
                column,deriv=border
                f+=deriv*a[n,-1]
                J+=csr_matrix(column[:,None])@csr_matrix(([1.],([0],[self.size-1])),shape=(1,self.size))
            freq.append(f)
            lu.append(splu(J.tocsc()))
        def inv(b):
            return np.array([m.solve(z) for m,z in zip(lu,b)])
        def apply(b,dw):
            out=dw*np.array(freq)
            for n in range(H+1):
                for j in range(-H,H+1):
                    k=n-j
                    if abs(k)>H or not k:continue
                    v=b[j] if j>=0 else b[-j].conjugate()
                    m=ops[abs(k)][j%2]
                    out[n]+=m@v if k>0 else (m@v.conjugate()).conjugate()
            return b+inv(out)
        return inv,apply

    def solve(self,w,a):
        anchor=a[1].copy()
        anchor/=np.linalg.norm(anchor)
        def pack(b,d):
            return np.r_[b[0].real,b[1:].copy().view(float).ravel(),d]
        def unpack(y):
            n=self.size
            return np.vstack((y[:n],y[n:-1].view(complex).reshape(-1,n))),y[-1]
        for it in range(12):
            f=self.residual(w,a)
            log(it,"St",w/np.pi,"res",np.linalg.norm(f),abs(f).max())
            if np.linalg.norm(f)<1e-10:return w,a
            inv,apply=self.jac(w,a)
            def mat(y):
                b,d=unpack(y)
                return pack(apply(b,d),np.vdot(anchor,b[1]).imag)
            rhs=pack(-inv(f),0)
            hist=[]
            op=LinearOperator((len(rhs),len(rhs)),matvec=mat,dtype=float)
            y,err=gmres(op,rhs,rtol=1e-7,restart=110,maxiter=2,callback=hist.append,callback_type='pr_norm')
            b,d=unpack(y)
            log("gmres",len(hist),hist[-1],np.linalg.norm(b),d)
            if err and hist[-1]>1e-3:raise ArithmeticError("GMRES")
            del apply,inv,op
            a=a+b
            w+=d
        raise ArithmeticError("Newton")


if __name__=="__main__":
    params=tuple(map(int,sys.argv[1:7]))
    grid=Weak(*params)
    w,a=grid.seed()
    log("initial",w,np.linalg.norm(a))
    w,a=grid.solve(w,a)
    if len(sys.argv)>7:np.savez(sys.argv[7],w=w,a=a,params=params)
