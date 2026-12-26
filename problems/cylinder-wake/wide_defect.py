"""A solenoidal test entirely beyond the end of the spline trial."""
from probe_bound import B,check
from flint import ctx
ctx.prec=112


def diff(p):
    return [k*v for k,v in enumerate(p)][1:]


def add(p,q):
    return [(p[i] if i<len(p) else 0)+(q[i] if i<len(q) else 0)
            for i in range(max(len(p),len(q)))]


def polynomial(i,j):
    p=[B(1)]
    for k in range(j):
        p=add(diff(p),[0]+[-2*v for v in p])
    for k in range(i):
        p=add([-(1+j+2*k+l)*v/2 for l,v in enumerate(p)],[0,0]+p)
    return list(reversed(p))


def evaluate(p,z):
    val=B(0)
    for a in p:val=val*z+a
    return val


def test():
    d=B("-1.31632751",".001")
    nu=B(".02")
    b=(4*nu).sqrt()
    polys={(i,j):polynomial(i,j) for i in range(4) for j in (0,1,2)}
    def jet(z,w):
        a=1-z*z
        return a**3,-6*z*a*a/w,6*a*(5*z*z-1)/w**2,24*z*(3-5*z*z)/w**3
    def cell(x,y):
        z=y/(b*x.sqrt())
        H=(-z*z).exp()/(b*(B.pi()*x).sqrt())
        def h(i,j):
            return H*evaluate(polys[i,j],z)/(x**i*(b*x.sqrt())**j)
        def rot(i,j):
            return -nu*h(i+1,j+1)-h(i,j+1)
        g=1/(2*B.pi()*(x*x+y*y))
        X=1+d*(H-x*g)
        Y=d*(y*H/(2*x)-y*g)
        f=2*g/(x*x+y*y)
        Xx=d*(h(1,0)-g+x*x*f)
        Xy=d*(h(0,1)+x*y*f)
        Yx=d*(-nu*h(1,1)+x*y*f)
        Yy=-Xx
        a,p,q,r=jet((x-750)/250,250)
        e,l,m,n=jet((y-6)/4,4)
        G1=nu*(q*l+a*n)+X*p*l+Y*a*m-Xx*a*l+Yx*p*e
        G2=-nu*(r*e+p*m)-X*q*e-Y*p*l-Xy*a*l+Yy*p*e
        density=-nu*d*rot(2,0)+d*d*((H-x*g)*rot(1,0)+(y*H/(2*x)-y*g)*rot(0,1))
        return density,abs(G1).upper()**2+abs(G2).upper()**2
    def primitive(s):
        return s-s**3+3*s**5/5-s**7/7
    def axis(c,w,N):
        for k in range(N):
            l=2*B(k)/N-1
            r=2*B(k+1)/N-1
            yield c+w*l.union(r),w*(primitive(r)-primitive(l))
    total=norm=B(0)
    for x,u in axis(750,250,100):
        for y,v in axis(6,4,100):
            density,G=cell(x,y)
            total+=u*v*density
            norm+=G*B(".4")
    print(total,norm.sqrt())
    check(total<B("-.00055") and norm.sqrt()<B(".271"))


if __name__=="__main__":
    test()
