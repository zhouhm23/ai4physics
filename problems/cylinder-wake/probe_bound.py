"""Rigorous local frequency functional, not an existence proof."""
from flint import arb as B, acb as Z, arb_mat, ctx
import numpy as np

ctx.prec=128
I=Z(0,1)
order=24
rule=[B.legendre_p_root(order,j,weight=True) for j in range(order)]
nodes=[(x+1)/2 for x,w in rule]
weights=[w/2 for x,w in rule]


def check(v):
    if not v:raise ArithmeticError("frequency check")


def bump(z,h):
    a=z*(1-z)
    b=1-2*z
    return 64*a**3,192*a*a*b/h,384*a*(b*b-a)/h**2,384*b*(b*b-6*a)/h**3


def envelope(x,X,L):
    a,b,c,d=bump((x-X)/L,L)
    r=x.exp()
    u=I*r*B('.55')
    return r,u.exp(),a,b+u*a,c+2*u*b+(u+u*u)*a,d+3*u*c+3*(u+u*u)*b+(u+3*u*u+u**3)*a


def angular(t,T):
    return (t.cos(),t.sin(),*bump((1+t/T)/2,2*T))


def table(h):
    def rows(z):
        y=1-z
        return ([y*y*(1+2*z),z*y*y*h,z*z*(1+2*y),-z*z*y*h],
                [-6*z*y/h,y*(1-3*z),6*z*y/h,z*(3*z-2)])
    return [arb_mat([rows(z)[j] for z in nodes]) for j in (0,1)]


def fields(data,i,j,dx,dt):
    A,D=table(dx)
    C,F=table(dt)
    p,q=[],[]
    for f in data:
        m=arb_mat([[B(float(f[k%2,l%2,i+k//2,j+l//2])) for l in range(4)] for k in range(4)])
        p.append((D*m*C.transpose()).entries())
        q.append((A*m*F.transpose()).entries())
    return zip(*p),zip(*q)


def modes(y):
    return [Z(y[0])]+[Z(a,b) for a,b in zip(y[1::2],y[2::2])]


def square(z):
    return z.real*z.real+z.imag*z.imag


def verify(file):
    with np.load(file) as data:
        x,t,y=data["x"],data["t"],data["jets"]
    check(y.shape==(13,2,2,47,15) and abs(y).max()<100)
    check(x.shape==(47,) and t.shape==(15,) and t[0]==0)
    for k,f in enumerate(y):
        check(not f[:,((k+1)//2)%2,:,0].any())
    x=[B(float(a)) for a in x]
    t=[B(float(a)) for a in t]
    L=x[-1]-x[0]
    T=t[-1]
    check(x[0]>1 and x[-1].exp()<23 and 1<L<2 and B('.45')<T<B('.5'))
    mass=force=Z(0)
    err=norm=B(0)
    maximum=B(0)
    for i in range(46):
        dx=x[i+1]-x[i]
        check(B('.02')<dx<B('.06'))
        ax=[envelope(x[i]+dx*z,x[0],L) for z in nodes]
        for j in range(14):
            dt=t[j+1]-t[j]
            check(B('.02')<dt<B('.06'))
            at=[angular(t[j]+dt*z,T) for z in nodes]
            r,_,A,C,D,_=envelope(x[i].union(x[i+1]),x[0],L)
            _,_,a,b,c,_=angular(t[j].union(t[j+1]),T)
            maximum=max(maximum,((abs((C-A)*b)+abs(A*c+(2*C-D)*a)/2)/r**2).upper())
            pp,qq=fields(y,i,j,dx,dt)
            for wx,(r,phase,A,C,D,E) in zip(weights,ax):
                for wt,(co,sn,a,b,c,d) in zip(weights,at):
                    p=modes(next(pp))
                    q=modes(next(qq))
                    p[0]+=(r-1/r)*sn
                    q[0]+=(r-2+1/r)*co
                    P,Q=C*a,A*b
                    l,m=(C-A)*b,A*c+(2*C-D)*a
                    lx,lt=(E-2*D)*a+(C-2*A)*c,D*b+A*d
                    diag=2*sum(q[n]*q[n-1].conjugate()-p[n]*p[n-1].conjugate() for n in range(1,7))
                    mix=sum(q[n]*p[n-1].conjugate()+p[n]*q[n-1].conjugate() for n in range(1,7))
                    w=2*dx*dt*wx*wt
                    mass+=w*phase*(q[1]*Q+p[1]*P)
                    force-=w*phase/r**2*(diag*l-mix*m+(q[1]*lt+p[1]*lx)/50)
                    u=I*B('.514')*Q-lt/(50*r**2)+(l*co+(D-C)*a*sn)/r
                    v=-I*B('.514')*P+lx/(50*r**2)+((A*c+P)*co+l*sn)/r
                    u-=(2*l*q[0]-m*p[0])/r**2
                    v-=(m*q[0]+2*l*p[0])/r**2
                    var=2*sum(square(h) for h in p[1:]+q[1:])
                    err+=w*(square(u)+square(v)+var*(4*square(l)+square(m))/r**4)
                    norm+=w*(square(P)+square(Q))
    check(16*B(10)**23*B('.06')**30/(1-B('.06'))<B('1e-10'))
    extra=B(0,'1e-10')
    mass+=Z(extra,extra)
    force+=Z(extra,extra)
    err=(err+extra).sqrt()
    norm=(norm+extra).sqrt()
    st=I*force/mass/B.pi()
    check(abs(mass)>B('6.097') and err<B('1.272') and norm<B('3.125') and maximum<B('.625'))
    check(abs(st.imag)>B('1.03e-8'))
    for r,lo,hi in [('1.5e-7',None,None),('.0001','.1637306','.1637440'),
                    ('.001','.1636707','.1638039'),('.005','.1634035','.1640711'),
                    ('.018','.1625225','.1649521')]:
        r=B(r)
        h=r*(err+maximum*r+abs(B.pi()*st-B('.514'))*norm/B(2).sqrt())
        h/=B.pi()*(abs(mass)-r*norm/B(2).sqrt())
        if lo is None:
            check(h<abs(st.imag))
        else:
            check(B(lo)<st.real-h and st.real+h<B(hi))
    print("Complex frequency proxy",st)
    print("mass, linear, test norm, quadratic",abs(mass),err,norm,maximum)


if __name__=="__main__":
    verify("probe.npz")
