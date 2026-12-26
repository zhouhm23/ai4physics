"""Direct time convolution, interface and force checks for joined.py."""
from joined import Joint, np, sys, BSpline
from spline_check import signed, reactions
from probe_export import samples


def bulk(trial,w,p,q,l,wt,mass,n):
    X,T,L=trial
    H=len(l)-1
    cor=lambda u:sum(signed(u,k)*signed(l,n-k) for k in range(n-H,H+1))
    return (X.conj().T@(wt*cor(q))+T.conj().T@(-wt*cor(p))
            +.02*L.conj().T@(wt*l[n])
            +1j*n*w*(X.conj().T@(mass*p[n])+T.conj().T@(mass*q[n])))


def interface(g,a,n):
    m=g.g.size
    s=g.s
    u=a[:m].reshape(-1,55)
    z=a[m:-1].reshape(-1,55)
    def angles(v):
        e=np.zeros((len(v),57),complex)
        e[:,1:-1]=v
        if n%2:
            e[:,0]=v[:,0]
            e[:,-1]=v[:,-1]
        return e
    def left(x):
        return BSpline(np.r_[[x[0]]*3,x,[x[-1]]*3],np.eye(len(x)+2),3)
    r=left(g.g.xg)
    b=angles(np.vstack((np.zeros((2,55)),u)))
    e=left(s.tg)
    h=g.g.xg[-1]
    psi=r(h)@b+(n%2)*a[-1]
    der=r(h,1)@b
    phase=1j*n*s.speed*60
    y1=psi+(der+phase*psi)*(s.xg[1]-s.xg[0])/3
    v=np.vstack((psi,y1,angles(z)))
    t=left(s.xg)
    # Compare against the actual shell operators on all quadrature points.
    radius=np.exp(s.x)
    y=-1j*n*s.speed*radius[:,None]
    A=t(s.x)
    D=t(s.x,1)+y*A
    DD=t(s.x,2)+2*y*t(s.x,1)+(y*y+y)*A
    C=e(s.t)
    p=D@v@C.T
    q=A@v@e(s.t,1).T
    l=DD@v@C.T+A@v@e(s.t,2).T
    return max(abs(mat@a[g.cut:]-ref.ravel()).max()
               for mat,ref in zip(s.trial[n],(p,q,l)))


def audit(g,w,a):
    m,c,s=g.g.size,g.cut,g.s
    H=len(a)-1
    err=max(interface(g,v,n) for n,v in enumerate(a))
    raw=np.zeros_like(a)
    inner=a[:,:m]
    fields=g.g.fields(inner,True)
    outer=s.values(a[:,c:])
    h,r,hg,gg=outer[3:]
    for n in range(H+1):
        raw[n,:m]=bulk(g.g.trial[n%2],w,*fields,g.g.wt,g.g.mass,n)
        row=bulk(s.trial[n],w,*outer[:3],s.wt,s.mass,n)
        p,q=s.rim[n][:2]
        kin=sum(signed(v,j)*signed(v,n-j) for j in range(n-H,H+1) for v in (h,r))/2
        radial=kin+.02*(hg[n]-r[n])
        tang=-.02*(gg[n]+h[n])
        R=s.R
        radial+=s.bc[n][1]*R*(r[n]-(0 if n else R*np.cos(s.t)))
        tang+=s.bc[n][0]*R*(h[n]-(0 if n else R*np.sin(s.t)))
        if not n:
            radial+=R**2*s.drag*s.pressure[0]
            tang-=R**2*s.drag*s.pressure[1]
        row+=q.conj().T@(s.ew*radial)+p.conj().T@(s.ew*tang)
        if not n%2:row[-1]=a[n,-1]
        raw[n,c:]+=row
    actual=np.linalg.norm(g.residual(w,a))
    print("St, direct, replay, derivative difference",w/np.pi,np.linalg.norm(raw),actual,err)
    if not (np.linalg.norm(raw)<1e-8 and actual<1e-8 and err<1e-8):
        raise ArithmeticError("replay")
    print("wall moments",reactions(g.g,w,inner,.8))
    z=a[0,g.g.size:-1].real.reshape(-1,55)[-1]
    rim=BSpline(np.r_[[0]*3,s.tg,[s.tg[-1]]*3],np.r_[0,z,0],3)
    deficit=(rim(0.,1)-2+1/s.R)/s.R
    d=s.drag
    lead=d*(1/np.sqrt(.08*np.pi*s.R)-1/(2*np.pi*s.R))
    print("axis perturbation, heat, second order",deficit,lead,lead-d*d/(.16*np.pi*s.R))
    print("first angular width / heat length",s.tg[1]*np.sqrt(s.R/.08))
    for v,wt in [(fields[2],g.g.wt),(outer[2],s.wt)]:
        print("enstrophy times viscosity",.02*(abs(v[0])**2+2*(abs(v[1:])**2).sum(0))@wt)


def archive(g,a,path):
    jets=[]
    for n,f in enumerate(a):
        z=np.zeros((135,57),complex)
        z[2:,1:-1]=f[:g.g.size].reshape(133,55)
        if n%2:
            z[:,0]=z[:,1]
            z[:,-1]=z[:,-2]
        y=np.array([[X@z@T.T for T in samples(g.g.tg)] for X in samples(g.g.xg)])
        y[:,n%2,:,0]=0
        jets.append(y.real)
        if n:jets.append(y.imag)
    np.savez_compressed(path,x=g.g.xg[22:69],t=g.g.tg[:29],
                        jets=np.array(jets)[:,:,:,22:69,:29])


if __name__=="__main__":
    with np.load(sys.argv[3]) as f:
        w,a=f["w"].item(),f["a"]
        grids=f["x"],f["t"],f["shell"]
    g=Joint(sys.argv[1],None if sys.argv[2]=="480" else sys.argv[2],len(a)-1)
    if not all(np.array_equal(x,y) for x,y in zip(grids,(g.g.xg,g.g.tg,g.s.xg))):
        raise ValueError("grid")
    audit(g,w,a)
    if len(sys.argv)>4:archive(g,a,sys.argv[4])
