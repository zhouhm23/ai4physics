"""Harmonic exterior moment closure on nested annuli. Numerical only."""
from extended import BSpline, Extended, Matched, np, sys
from matching import correction


class Moments:
    modes=24
    decay=.5

    def traces(self,a,increment=False):
        h,g=self.rim(a)[:2]
        if increment:
            h[0]-=self.far[0]
            g[0]-=self.far[1]
        else:
            h[0]-=self.inlet[0]
            g[0]-=self.inlet[1]
        R=self.shape[2]
        return g/R,-h/R

    def moment(self,w,a):
        R=self.shape[2]
        t=self.t
        weights=self.ew*R**2/np.pi
        k=np.arange(1,self.modes+1)
        s,c=np.sin(t),np.cos(t)
        beta=4*np.maximum(-c,0)
        x,y=self.traces(a)
        def wave(u):
            return np.fft.irfft(u,n=3*self.H+1,axis=0,norm="forward")
        def coefficients(u):
            return np.fft.rfft(u,axis=0,norm="forward")[:self.H+1]
        u,v=wave(x),wave(y)
        transport=np.clip(4*c-2,0,1)
        mu=(.02*(k+1)/R)[:,None]
        columns=[]
        rows=[]
        nonlinear=[]
        freq=[]
        values=[]
        xx,yy,xy=map(coefficients,(u*u,v*v,u*v))
        for n in range(self.H+1):
            j=n%2
            angle=np.outer(k,t)-j*np.pi/2
            left=np.cos(angle)*weights
            right=np.sin(angle)*weights
            X,T=self.edge[j][:2]
            ar,at=correction(R,t,n,w)
            Ld=-(left@ar+right@at)
            time=(1j*n*R/k)[:,None]*left
            Lx=(mu-beta)*left-right*s+w*time
            Ly=(mu-beta)*right-right*c
            den=k+1+self.decay+1j*n*w*R
            scale=((k+1)/den)[:,None]
            shear=.02j*n*transport
            Ly=Ly-right*(w*shear)
            A=(scale-1)*left
            B=-scale*left
            D=(2*scale-1)*right
            columns.append(T.T@(np.pi*left.T))
            row=((T.T@Lx.T-X.T@Ly.T)/R).T
            row[:,-1]+=Ld
            rows.append(row)
            nonlinear.append((A,B,D))
            derivative=time@x[n]
            if n:
                pressure=(s if j else c)/(2*np.pi*R)
                derivative-=(Ld+left@pressure)*a[n,-1]/w
            derivative-=right@(shear*y[n])
            derivative-=1j*n*R*scale[:,0]/den*(left@(xx[n]-yy[n])+2*right@xy[n])
            freq.append(derivative)
            values.append(Lx@x[n]+Ly@y[n]+Ld*a[n,-1]+A@xx[n]+B@yy[n]+D@xy[n])
        U=np.array(columns)
        C=np.array(rows)
        def derivative(b,dw):
            du,dv=map(wave,self.traces(b,True))
            p,q,r=map(coefficients,(2*u*du,2*v*dv,u*dv+v*du))
            return dw*np.array(freq)+np.array([A@i+B@j+D@l for (A,B,D),i,j,l in zip(nonlinear,p,q,r)])
        def tangential(z):
            return np.array([-self.edge[n%2][0].T@(self.ew*R**2*.02j*n*transport*f)
                             for n,f in enumerate(z)])
        return U,C,np.array(values),derivative,tangential

    def residual(self,w,a):
        out=super().residual(w,a)
        U,_,z,_,tan=self.moment(w,a)
        return out+tan(w*self.traces(a)[1])+(U@z[:,:,None])[:,:,0]

    def jac(self,w,a):
        inv,base=super().jac(w,a)
        U,C,_,derivative,tan=self.moment(w,a)
        W=inv(U.astype(complex))
        K=np.linalg.inv(np.eye(self.modes)+C@W)
        def update(b):
            return b-(W@(K@(C@b[:,:,None])))[:,:,0]
        def action(b,dw):
            extra=tan(w*self.traces(b,True)[1]+dw*self.traces(a)[1])
            return b+update(base(b,dw)-b+inv(extra)+(W@derivative(b,dw)[:,:,None])[:,:,0])
        return lambda f:update(inv(f)),action


class Inner(Moments,Matched):
    pass


class Grown(Moments,Matched):
    max_radius=72

    @staticmethod
    def radial_grid(N,R,stretch,nested=False):
        if R<36 or R%12 or N!=92+(R//12-3)*20 or stretch!=8 or nested:
            raise ValueError("expected nested outer strips")
        x=Extended.radial_grid(92,36,8)
        for i in range(36,R,12):
            u=np.linspace(x[-1],np.log(i+12),21)
            f=lambda x:x+.08*np.expm1(x)
            y=np.linspace(f(u[0]),f(u[-1]),21)
            for _ in range(8):
                u-=(f(u)-y)/(1+.08*np.exp(u))
            x=np.r_[x,u[1:]]
        return x


def solve(source,target,R):
    with np.load(source) as f:
        a,w=f["a"],f["w"].item()
        if "params" in f and tuple(f["params"])!=(72,40,24,6,4,8):
            raise ValueError("expected the matched 24 grid")
        x=f["x"] if "x" in f else Matched.radial_grid(72,24,8)
    if R not in (24,36,48,60,72):
        raise ValueError("unsupported radius")
    g=Inner(72,40,24,6,4,8) if R==24 else Grown(92+(R//12-3)*20,40,R,6,4,8)
    g.activate()
    if len(x)!=len(g.xg) and len(x)!=len(g.xg)-20:
        raise ValueError("expected the same or previous grid")
    if not np.array_equal(x,g.xg[:len(x)]):
        raise ValueError("grid")
    def knots(z):
        return np.r_[[z[0]]*3,z,[z[-1]]*3]
    t=knots(g.xg)
    r=((t[1:-3]+t[2:-2]+t[3:-1])/3)[2:]
    def mat(z):
        return BSpline(knots(z),np.eye(len(z)+2),3)(np.clip(r,0,z[-1]))[:,2:]
    op=mat(g.xg)
    old=mat(x)
    init=np.empty((7,g.size),complex)
    init[:,-1]=a[:,-1]
    for n,f in enumerate(a):
        y=old@f[:-1].reshape(len(x),41)
        phase=np.maximum(np.exp(r)-np.exp(x[-1]),0)
        y*=np.exp(-.55j*n*phase[:,None])
        init[n,:-1]=np.linalg.solve(op,y).ravel()
    w,a=g.solve(w,a if len(x)==len(g.xg) else init)
    print("force",a[0,-1],abs(a[1,-1]))
    np.savez(target,x=g.xg,t=g.tg,w=w,a=a)


if __name__=="__main__":
    solve(sys.argv[1],sys.argv[2],int(sys.argv[3]))
