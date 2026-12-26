"""Numerical annular continuation in a downstream moving time phase."""
from spline import (np, sys, basis, BSpline, kron, diags, csr_matrix,
                    LinearOperator, gmres, splu)
from scipy.sparse import hstack, eye as speye, bmat, block_diag
from angular import Large
from spline import Weak
from matching import correction


class Shell:
    def __init__(self,path,N,R,H=3,q=4,speed=.53):
        with np.load(path) as f:
            x,t,w,f0=f["x"],f["t"],f["w"].item(),f["a"]
        if abs(np.exp(x[-1])-60)>1e-10 or len(t)!=55:
            raise ValueError("expected the refined trace at r=60")
        self.w,self.H,self.R,self.N,self.speed=w,H,R,N,speed
        self.xg=np.linspace(x[-1],np.log(R),N+1)
        self.tg=t
        self.size=(N+1)*55+111
        self.drag=f0[0,-1].real
        self.x,wx,A=basis(self.xg,q)
        self.t,wt,B=basis(t,q)
        self.mass=(2*wx[:,None]*wt).ravel()
        rr=np.exp(np.repeat(self.x,len(self.t)))
        ss=np.tile(np.sin(self.t),len(self.x))
        cc=np.tile(np.cos(self.t),len(self.x))
        self.wt=self.mass/rr**2
        self.base=((rr-1/rr)*ss,(rr-2+1/rr)*cc,2*ss)
        self.edge0=((R-1/R)*np.sin(self.t),(R-2+1/R)*np.cos(self.t),
                    (R-1/R)*np.cos(self.t),-(R-2+1/R)*np.sin(self.t))
        eye=np.eye(N+3)
        E=[csr_matrix(u[None,:]) for u in
           (eye[-1],3*(eye[-1]-eye[-2])/(self.xg[-1]-self.xg[-2]))]
        self.trial=[]
        self.rim=[]
        self.offset=[]
        self.bc=[]
        self.ew=2*wt/R**2
        beta=4*np.maximum(-np.cos(self.t),0)
        for n in range(H+1):
            def op(A,j):
                T=B[j][:,1:-1].tolil()
                if n%2:
                    T[:,0]+=B[j][:,0]
                    T[:,-1]+=B[j][:,-1]
                return kron(A,T.tocsr(),format="csr")
            r=np.exp(self.x)
            z=-1j*n*speed*r
            shift=diags(z)
            D=A[1]+shift@A[0]
            DD=A[2]+2*shift@A[1]+diags(z*z+z)@A[0]
            full=[op(D,0),op(A[0],1),op(DD,0)+op(A[0],2)]
            gauge=np.repeat([1,1+1j*n*speed*60*(self.xg[1]-self.xg[0])/3],55)*(n%2)
            I=speye(55)
            scale=(self.xg[1]-self.xg[0])/(x[-1]-x[-2])
            transform=bmat([[None,I],[-scale*I,(1+scale+1j*n*speed*60*(self.xg[1]-self.xg[0])/3)*I]],format="csr")
            def aug(a):
                return hstack([a[:,:110]@transform,a[:,110:],csr_matrix((a[:,:110]@gauge)[:,None])],format="csr")
            self.trial.append(tuple(aug(a) for a in full))
            self.offset.append(tuple(b if n==0 else 0 for b in self.base))
            d=E[1]-1j*n*speed*R*E[0]
            edge=[op(d,0),op(E[0],1),op(d,1),op(E[0],2)]
            self.rim.append(tuple(aug(a) for a in edge))
            self.bc.append((beta+.02j*n*w*np.clip(4*np.cos(self.t)-2,0,1),beta))
        self.pressure=correction(R,self.t,0,w)

    def values(self,a):
        p,q,l=np.array([[m@f+b for m,b in zip(M,B)] for f,M,B in zip(a,self.trial,self.offset)]).transpose(1,0,2)
        h,g,hg,gg=np.array([[m@f for m in M] for f,M in zip(a,self.rim)]).transpose(1,0,2)
        for z,b in zip((h,g,hg,gg),self.edge0):
            z[0]+=b
        return p,q,l,h,g,hg,gg

    def residual(self,a):
        p,q,l,h,g,hg,gg=self.values(a)
        def mul(f,k):
            def wave(u):
                return np.fft.irfft(u,n=3*self.H+1,axis=0,norm="forward")
            return np.fft.rfft(wave(f)*wave(k),axis=0,norm="forward")[:self.H+1]
        x,y=mul(q,l),mul(p,l)
        f=(mul(h,h)+mul(g,g))/2+.02*(hg-g)
        b=-.02*(gg+h)
        R=self.R
        f[0]+=self.drag*R**2*self.pressure[0]
        b[0]-=self.drag*R**2*self.pressure[1]
        g[0]-=R*np.cos(self.t)
        h[0]-=R*np.sin(self.t)
        out=np.zeros_like(a)
        for n,((P,Q,L),(X,T,_,_),(c,d)) in enumerate(zip(self.trial,self.rim,self.bc)):
            out[n]=(P.conj().T@(self.wt*x[n]+1j*n*self.w*self.mass*p[n])+
                    Q.conj().T@(-self.wt*y[n]+1j*n*self.w*self.mass*q[n])+
                    .02*L.conj().T@(self.wt*l[n])+
                    T.conj().T@(self.ew*(f[n]+R*d*g[n]))+
                    X.conj().T@(self.ew*(b[n]+R*c*h[n])))
        out[::2,-1]=a[::2,-1]
        return out

    def matrices(self,a,band=None):
        p,q,l,h,g,_,_=self.values(a)
        blocks=[]
        lu=[]
        for n,((P,Q,L),(X,T,XT,TT),(c,d)) in enumerate(zip(self.trial,self.rim,self.bc)):
            def mat(x,w,y):
                return x.conj().T@y.multiply(w[:,None]).tocsr()
            row=[]
            for j in range(n-self.H,self.H+1):
                k=n-j
                if band is not None and abs(k)>band:continue
                def get(v):
                    return v[k] if k>=0 else v[-k].conjugate()
                u,v,z=self.trial[abs(j)]
                A,B=self.rim[abs(j)][:2]
                if j<0:
                    u,v,z,A,B=(m.conj() for m in (u,v,z,A,B))
                J=(mat(P,self.wt*get(q),z)-mat(Q,self.wt*get(p),z)+
                   mat(P,self.wt*get(l),v)-mat(Q,self.wt*get(l),u)+
                   mat(T,self.ew*get(h),A)+mat(T,self.ew*get(g),B))
                if k==0:
                    J+=.02*(mat(L,self.wt,L)+mat(T,self.ew,XT-T)-mat(X,self.ew,TT+X))
                    J+=1j*n*self.w*(mat(P,self.mass,P)+mat(Q,self.mass,Q))
                    J+=self.R*(mat(X,self.ew*c,X)+mat(T,self.ew*d,T))
                    if n%2==0:J+=diags(np.r_[np.zeros(self.size-1),1])
                    lu.append(J.tocsr())
                else:
                    row.append((j,J.tocsr()))
            blocks.append(row)
        return lu,blocks


class Joint:
    solve=Weak.solve

    def __init__(self,path,source,H=4):
        with np.load(path) as f:
            self.w=f["w"].item()
            inner=f["a"][:H+1,:-1]
            x=f["x"]
            tg=f["t"]
        if source is None:
            R,N=480,84
            outer=np.empty((0,(N+1)*55+1))
        else:
            with np.load(source) as f:
                outer=f["a"]
                R=round(np.exp(f["x"][-1]))
                N=len(f["x"])-1
        self.H=H
        if H<3 or H>6 or len(outer)>H+1:raise ValueError("time order")
        self.g=Large(132,54,60,H,4,8)
        if not np.array_equal(self.g.xg,x) or not np.array_equal(self.g.tg,tg):
            raise ValueError("interior grid")
        self.s=Shell(path,N,R,H)
        if outer.shape[1]!=self.s.size-110:raise ValueError("shell size")
        self.cut=self.g.size-110
        self.size=self.cut+self.s.size
        a=np.zeros((H+1,self.size),complex)
        a[:,:self.g.size]=inner
        a[:len(outer),self.g.size:]=outer
        a[1::2,-1]-=inner[1::2,-1]
        self.seed=a

    def residual(self,w,a):
        g,s=self.g,self.s
        y=np.zeros_like(a)
        p,q,l=g.fields(a[:,:g.size],True)
        def mul(u,v):
            def wave(f):
                return np.fft.irfft(f,n=3*self.H+1,axis=0,norm="forward")
            return np.fft.rfft(wave(u)*wave(v),axis=0,norm="forward")[:self.H+1]
        u,v=mul(q,l),mul(p,l)
        for n in range(self.H+1):
            P,Q,L=g.test[n%2]
            y[n,:g.size]=(P.T@(g.wt*u[n]+1j*n*w*g.mass*p[n])+
                          Q.T@(-g.wt*v[n]+1j*n*w*g.mass*q[n])+.02*L.T@(g.wt*l[n]))
        s.w=w
        y[:,self.cut:]+=s.residual(a[:,self.cut:])
        return y

    def jac(self,w,a,core_band=None,shell_band=None):
        g,s=self.g,self.s
        H=self.H
        M=g.size
        c=self.cut
        s.w=w
        diag,blocks=s.matrices(a[:,c:],shell_band)
        width=H if core_band is None else min(core_band,H)
        px,pt,lap=g.fields(a[:,:M],True)
        ops=[]
        for k in range(width+1):
            row=[]
            for j in range(2):
                P,Q,L=g.test[(j+k)%2]
                p,q,l=g.trial[j]
                def mul(x,y,z):
                    return x.T@z.multiply((y*g.wt)[:,None]).tocsr()
                D=mul(P,pt[k],l)-mul(Q,px[k],l)+mul(P,lap[k],q)-mul(Q,lap[k],p)
                if k==0:
                    D+=.02*mul(L,np.ones_like(lap[k]),l)
                row.append(D.tocsr())
            ops.append(row)
        lu=[]
        freq=np.zeros_like(a)
        for n in range(H+1):
            mass=1j*n*g.lin[n%2][1]
            freq[n,:M]=mass@a[n,:M]
            P,Q,_=s.trial[n]
            vec=a[n,c:]
            freq[n,c:]+=1j*n*(P.conj().T@(s.mass*(P@vec))+Q.conj().T@(s.mass*(Q@vec)))
            J=block_diag((ops[0][n%2]+w*mass,csr_matrix((self.size-M,self.size-M))),format="csr")
            J+=block_diag((csr_matrix((c,c)),diag[n]),format="csr")
            lu.append(splu(J.tocsc()))
        def inv(b):
            return np.array([m.solve(y) for m,y in zip(lu,b)])
        def apply(b,dw):
            y=dw*freq
            for n,row in enumerate(blocks):
                for j in range(n-width,min(n+width,H)+1):
                    k=n-j
                    if not k:continue
                    x=b[j,:M] if j>=0 else b[-j,:M].conj()
                    op=ops[abs(k)][j%2]
                    y[n,:M]+=op@x if k>0 else (op@x.conj()).conj()
                for j,U in row:
                    y[n,c:]+=U@(b[j,c:] if j>=0 else b[-j,c:].conj())
            return b+inv(y)
        return inv,apply


if __name__=="__main__":
    g=Joint(sys.argv[1],sys.argv[2],int(sys.argv[4]))
    w,a=g.solve(g.w,g.seed)
    np.savez(sys.argv[3],x=g.g.xg,t=g.g.tg,w=w,a=a,shell=g.s.xg)
