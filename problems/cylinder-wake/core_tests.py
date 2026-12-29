"""Weak momentum tests in the wake core, with Gauss remainder bounds."""
from wide_data import B,check


def jet(t,w):
    a=1-t*t
    return a**3,-6*t*a*a/w,6*a*(5*t*t-1)/w**2,24*t*(3-5*t*t)/w**3


def axis(c,w,n):
    for k in range(n):
        x,h=B.legendre_p_root(n,k,weight=True)
        for sign in (-1,1):
            t=(x+sign)/2
            yield c+w*t,h*w/2,jet(t,w)


def velocity(x,y):
    b=B(".08").sqrt()
    pi=B.pi()
    s=1/x.sqrt()
    z=y*s/b
    g=(-z*z).exp()
    e=z.erf()
    r=(x*x+y*y).sqrt()
    phi=((r+x)/2).sqrt()/r
    px=phi*(1/(2*r)-x/r**2)
    py=phi*(y/(2*r*(r+x))-y/r**2)
    h=s*g/(b*pi.sqrt())
    a=1/(2*pi*r**2)
    v=(h-x*a,y*h/(2*x)-y*a)
    rt=B(2).sqrt()
    F=e-(rt*z).erf()+g*e/rt
    D=2*g/pi.sqrt()-rt*(g*g/pi.sqrt()+z*g*e)
    p=s*s*D/b-py*e-2*phi*h
    q=s**3*(F+z*D)/2+px*e-phi*y*h/x
    A=1/(4*(B(".04")*pi).sqrt())
    w=(A*p,A*q)
    return v,w


def moments(center,n=36):
    m=[B(0) for _ in range(5)]
    for x,wx,(a,p,q,r) in axis(750,250,n):
        for y,wy,(e,l,h,k) in axis(center,4,n):
            wt=-wx*wy
            X=(p*l+B(".02")*(q*l+a*k))*wt
            Y=(-q*e-B(".02")*(r*e+p*h))*wt
            xx=p*l*wt
            xy=(a*h-q*e)*wt
            vec=velocity(x,y)
            for i,(v,w) in enumerate(vec):
                m[i]+=v*X+w*Y
                for j in range(i+1):
                    f,g=vec[j]
                    m[2+i*(i+1)//2+j]+=(v*f-w*g)*xx*(1 if i==j else 2)+(v*g if i==j else v*g+w*f)*xy
    check(6*4000*B("1e12")/3**(2*n)<B("1e-14"))
    return [t+B(0,"1e-14") for t in m]


def coeff(m):
    d=B("-1.31632789",".0000126")
    return m[0]*d+m[2]*d*d,(m[1]+m[3]*d)*d*d,m[4]*d**4


def test():
    a,b,c=coeff(moments(6))
    for t,sign in ((B("1.145"),-1),(B("1.155"),1)):
        value=a+t*b+t*t*c
        print("face",t,value)
        check(sign*value>B("1.8e-6"))
    a,b,c=coeff(moments(14))
    print("excluded",a,b,c)
    check(b<0 and c<0 and a+B(".8")*b+B(".64")*c<B("-1.7e-5"))
    check(B(".38")*B(".00103")**2+B("1e-12")<B("4.1e-7"))


if __name__=="__main__":
    test()
