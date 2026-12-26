"""Enclose the mean residual after adding a second downstream profile."""
from wide_defect import B,check,polynomial,evaluate


def test():
    d=B("-1.31632751",".001")
    nu=B(".02")
    b=(4*nu).sqrt()
    pi=B.pi()
    A=d*d/(4*(2*pi*nu).sqrt())
    rt=B(2).sqrt()
    polys={(i,j):polynomial(i,j) for i in range(4) for j in (1,2)}
    def cell(x,y):
        s=1/x.sqrt()
        z=y*s/b
        G=(-z*z).exp()
        H=s*G/(b*pi.sqrt())
        def h(i,j):
            return H*evaluate(polys[i,j],z)/(x**i*(b*x.sqrt())**j)
        def rot(i,j):
            return -nu*h(i+1,j+1)-h(i,j+1)
        g=1/(2*pi*(x*x+y*y))
        U=d*(H-x*g)
        V=d*(y*H/(2*x)-y*g)
        rx,ry=d*rot(1,0),d*rot(0,1)
        base=-nu*d*rot(2,0)+U*rx+V*ry
        T=G*z.erf()
        S=G**2/pi.sqrt()
        J=-A*(rt*z).erf()+A*T/rt
        k=-rt*A
        j=k*(S+z*T)
        l=k*(-2*z*S+(1-2*z*z)*T)
        m=k*(4*z*z*S+(4*z**3-6*z)*T)
        n=k*((-4*z-8*z**3)*S+(-8*z**4+24*z*z-6)*T)
        P=s**2*j/b
        Q=s**3*(J+z*j)/2
        def derivatives(t,f,p,q):
            return (-s**(t+2)*(t*f+z*p)/2,s**(t+1)*p/b,
                    s**(t+4)*(t*(t+2)*f+(2*t+3)*z*p+z*z*q)/4,s**(t+2)*q/b**2)
        ax,ay,axx,ayy=derivatives(3,-l/b**2,-m/b**2,-n/b**2)
        cx,cy,cxx,cyy=derivatives(5,-(3*J+5*z*j+z*z*l)/4,
            -(8*j+7*z*l+z*z*m)/4,-(15*l+9*z*m+z*z*n)/4)
        heat=-d*d*H*h(0,1)/x+cx-nu*(axx+cxx+cyy)
        linear=heat+P*rx+Q*ry+U*(ax+cx)+V*(ay+cy)
        quad=P*(ax+cx)+Q*(ay+cy)
        return base,linear,quad
    def primitive(s):
        return s-s**3+3*s**5/5-s**7/7
    def axis(c,w,N):
        for k in range(N):
            l=2*B(k)/N-1
            r=2*B(k+1)/N-1
            yield c+w*l.union(r),w*(primitive(r)-primitive(l))
    a=p=q=B(0)
    for x,u in axis(750,250,100):
        for y,v in axis(6,4,100):
            e,f,g=cell(x,y)
            a+=u*v*e
            p+=u*v*f
            q+=u*v*g
    print(a,p,q)
    for t,sign in ((B(".8"),-1),(B("1.7"),1)):
        value=a+t*p+t*t*q
        print(value)
        check(sign*value>B(".00001"))


if __name__=="__main__":
    test()
