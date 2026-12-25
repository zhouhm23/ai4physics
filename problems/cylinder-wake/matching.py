"""Finite annulus with analytic force feedback. Exploratory, not validated."""
from spline import Weak, step, np, sys, log, diags, csr_matrix
from scipy.sparse import hstack
from spline_check import signed, embed, independent, measure, reactions


def append(matrix,column):
    return hstack([matrix,csr_matrix(column[:,None])],format="csr")


def correction(R,t,n,w):
    # Signed pressure and velocity contributions for force coefficient one.
    s,c=np.sin(t),np.cos(t)
    eta=4*np.maximum(-c,0)
    P=(s if n%2 else c)/(2*np.pi*R)
    if n==0:
        x=R*np.maximum(c,1e-4)
        u=R*s/np.sqrt(.08*x)
        heat=np.where(c>0,np.exp(-u*u)/np.sqrt(.08*np.pi*x),0)
        k2=R*s*heat/(2*x)
        radial=heat*c+k2*s
        tang=k2*c-heat*s
        b=.02*(.5+u*u)/R-eta
        return P+b*radial+(.02/R-eta)*(-1/(2*np.pi*R)),b*tang
    factor=1/(2j*np.pi*n*w*R**2)
    radial=factor*(s if n%2 else c)
    tang=factor*(-c if n%2 else s)
    beta=2*.02/R-eta
    return P-(radial*c-tang*s)+beta*radial,beta*tang


class Matched(Weak):
    def activate(self):
        R=self.shape[2]
        self.size+=1
        x=self.x[:,None]
        t=self.t
        r=np.exp(x)
        h,d,e=step(x,0,.8)
        for j in range(2):
            s,c=np.sin(t-j*np.pi/2),np.cos(t-j*np.pi/2)
            lift=[r*(1-h-d)*s,r*(1-h)*c,-r*(2*d+e)*s]
            self.test[j]=tuple(append(T,b.ravel()) for T,b in zip(self.test[j],lift))
            self.trial[j]=tuple(append(T,np.zeros(len(self.mass))) for T in self.trial[j])
            self.edge[j]=tuple(append(T,np.zeros(len(t))) for T in self.edge[j])
            P,Q,L=self.test[j]
            p,q,l=self.trial[j]
            X,T,XT,TT=self.edge[j]
            D=T.T@diags(self.ew)@(XT-T)-X.T@diags(self.ew)@(TT+X)
            self.lin[j]=(.02*(L.T@diags(self.wt)@l+D)+X.T@diags(self.robin)@X+T.T@diags(self.robin)@T,
                         P.T@diags(self.mass)@p+Q.T@diags(self.mass)@q)

    def border(self,n,w):
        R=self.shape[2]
        X,T=self.edge[n%2][:2]
        a,b=correction(R,self.t,n,w)
        column=T.T@(self.ew*R**2*a)-X.T@(self.ew*R**2*b)
        derivative=np.zeros_like(column)
        if n:
            pressure=np.cos(self.t-(n%2)*np.pi/2)/(2*np.pi*R)
            derivative=(T.T@(self.ew*R**2*pressure)-column)/w
        column[-1]=-1
        return column,derivative

    def residual(self,w,a):
        out=super().residual(w,a)
        for n,f in enumerate(a):
            out[n]+=self.border(n,w)[0]*f[-1]
        return out

def check(params,w,a):
    N,M,R,H,q,stretch=params
    g=Matched(*params)
    v=a[:,:-1]
    res,_=independent(g,w,v)
    for n in range(H+1):
        X,T=g.edge[n%2][:2]
        ar,at=correction(R,g.t,n,w)
        res[n]+=a[n,-1]*(T.T@(g.ew*R**2*ar)-X.T@(g.ew*R**2*at))
    print("Momentum residual",np.linalg.norm(res[:H+1]))
    if not np.linalg.norm(res[:H+1])<1e-8:raise ArithmeticError("direct convolution")
    aa=embed(g,v)
    g.activate()
    print("Wall rows",abs(g.residual(w,a)[:,-1]))
    if not np.linalg.norm(g.residual(w,a))<1e-8:raise ArithmeticError("wall rows")
    del g
    fine=Weak(2*N,2*M,R,H,q,stretch,nested=True)
    res,_=independent(fine,w,aa)
    # For compact tests the outer integrals cancel.
    print("Refined force and lift",reactions(fine,w,aa,.8))
    print("Interior dual norms",measure(fine,res,w))


if __name__=="__main__":
    with np.load(sys.argv[1]) as data:
        params=tuple(data["params"])
        w=data["w"].item()
        a=data["a"]
    if a.shape[1]==(params[0]+1)*(params[1]+1):
        g=Matched(*params)
        d,lift=reactions(g,w,a,.8)
        a=np.column_stack((a,np.zeros(len(a))))
        a[0,-1]=d
        g.activate()
        w,a=g.solve(w,a)
        if len(sys.argv)>2:np.savez(sys.argv[2],params=params,w=w,a=a)
        del g
    log("St, mean force, vertical first modulus",w/np.pi,a[0,-1],abs(a[1,-1]))
    check(params,w,a)
