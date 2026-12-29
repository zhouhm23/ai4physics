"""Curl bound on a pair of downstream rectangles."""
from wide_defect import B,check,polynomial,evaluate
from math import comb
from flint import acb

nu=B(".02")
pi=B.pi()
d=B("-1.31632789",".0000126")
lam=B("1.15",".005")
A=d*d/(4*(2*pi*nu).sqrt())
b=(4*nu).sqrt()
rt=B(2).sqrt()
polys={(i,j):polynomial(i,j) for i in range(5) for j in range(6-i)}


def cell(x,y,lam=lam):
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
    heat=cx-nu*(axx+cxx+cyy)
    # Remaining stream A D E
    D={}
    E={(0,0):z.erf()}
    fac=B(1)
    arg=acb(x,y)
    w=arg.rsqrt()
    for order in range(5):
        for i in range(order+1):
            t=order-i
            if t==0:
                # vertical Taylor bound at Y=0
                rad=abs(fac)*(order+B(".5"))*(order+B("1.5"))*s**(2*order+5)*y*y/2
                D[i,t]=B(0,rad.upper())
            else:
                D[i,t]=-fac*(w*acb(0,1)**t).real
            if t:E[i,t]=2*h(i,t-1)
            elif i:E[i,0]=2*nu*h(i-1,1)
        fac*=-(order+B(".5"))
        w/=arg
    def a(i,t):
        return A*sum(comb(i,r)*comb(t,k)*D[r,k]*E[i-r,t-k]
                     for r in range(i+1) for k in range(t+1))
    X=-a(3,0)-a(1,2)
    Y=-a(2,1)-a(0,3)
    G0=X+nu*(a(4,0)+2*a(2,2)+a(0,4))
    L=U+lam*(P+a(0,1))
    M=V+lam*(Q-a(1,0))
    curl=(-nu*d*rot(2,0)+lam*(heat+G0)+(1-lam)*d*d*H*h(0,1)/x
          -nu*d*d*H*(h(2,1)+y*h(1,2)/(2*x))
          +(-d*x*g+lam*(P+a(0,1)))*rx+(-d*y*g+lam*(Q-a(1,0)))*ry
          +lam*(L*(ax+cx+X)+M*(ay+cy+Y)))
    xx=d*(h(1,0)-g+4*pi*g*g*x*x)+lam*(-s**4*(2*j+z*l)/(2*b)+a(1,1))
    xy=d*(h(0,1)+4*pi*g*g*x*y)+lam*(s**3*l/b**2+a(0,2))
    yx=d*(-nu*h(1,1)+4*pi*g*g*x*y)+lam*(-s**5*(3*J+5*z*j+z*z*l)/4-a(2,0))
    return curl,xx,xy,yx,L,M


def test(N):
    err=B(0)
    integrated=B(0)
    vals=[B(0)]*6
    def axis(c,w):
        for j in range(N):
            yield c+B(w)*B(2*j+1,1)/(2*N)
    for x in axis(500,500):
        local=B(0)
        for y in axis(10,8):
            v=cell(x,y)
            local+=abs(v[0]).upper()*(((y-10)*(18-y)/8)**3/3).abs_upper().sqrt()
            err+=abs(v[0]).upper()**2
            vals=[max(u,abs(t).upper()) for u,t in zip(vals,v)]
        integrated+=local**2
    load=(integrated*1000/N).sqrt()*8/N
    print("weighted",load)
    print("maxima",vals)
    print("unweighted",(err*8000).sqrt()/N*32/pi**2)
    check(load<B("7.8e-6"))
    _,xx,xy,yx,u,v=vals
    check(xx<B(".000046") and xy+yx<B(".00675"))
    check(u+v<B(".03"))


def budget():
    from outer_budget import bound
    from patch_energy import verify
    bound(sharp=True)
    verify()
    R=B(".0003")
    eps=B(".0028")
    L=B("1.81")
    check(8/(pi*rt)<L)
    C=(L/pi.sqrt()).sqrt()
    t=B(".22")
    q=R/B(".004").sqrt()
    h=B("1e-18")
    S=B("4e-9")
    check(L/eps<B("6.37")/B(".004"))
    check(t*t*B("1.03")**2/(4*B(".011"))+B(".01")<B("1.83"))
    strain=B(".000046")*L*L+B(".00675")*16/(rt*pi*pi)
    m=t*B(66).sqrt()*C*4*R
    c=nu-eps-strain-t*q*B(8).sqrt()*C**2-m*m/B(".02")
    print("strain, surplus",strain,c)
    check(c>0)
    check(9*h*L+2*B("1.03")*h+S*S+2*S*(B(".02156")+B(".00504"))<B("1e-9"))
    check((9*L+B("1.03")+B(".007")*L)*R/eps.sqrt()<B(".3"))
    cost=B(".0002822")*R+B("4e-8")*q+B("3e-9")*R+B("9.101e-6")**2/(4*c)
    print("cost",cost,R**2)
    check(cost<R**2)


if __name__=="__main__":
    test(96)
    budget()
