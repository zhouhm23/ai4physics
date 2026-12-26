"""Second far profile and annular localization of all high time modes."""
from probe_bound import B,check

pi=B.pi()
rt=B(2).sqrt()
X=B(2)**23
R=X/4
M=B(".00085")
J=B(".0015")
N=B(".00030")
O=B("1e-7")
V=B("3e-6")


def low():
    def heat(p,m):
        return ((B(".16")*pi/p).sqrt()*X**(B("1.5")-p*m)/(p*m-B("1.5")))**(1/p)
    def radial(p,m):
        return (2*pi*X**(2-p*m)/(p*m-2))**(1/p)
    def field(p):
        return B("2.8")*heat(p,B(".5"))+B(".22")*radial(p,1)
    def vertical(p):
        return B(".5")*heat(p,1)+B(".22")*radial(p,1)
    w=B("2.6")*X**B("-.125")
    h=B("3.5")*X**B("-.35")
    t=B("1.2")*X**B("-.3")
    s=4/X.sqrt()
    d=55*X**B("-.625")
    check(field(B(4))<w and field(B(10))<h)
    check(vertical(B(20)/7)<t and vertical(B(4))<1/X.sqrt())
    check(28*heat(B(4),1)+2*radial(B(4),2)+2*w/X<d)
    # Norms of the second profile residual and its radial primitive
    check(117/(B("3.5").sqrt())<63 and 38*B(".8")/B("2.5").sqrt()<20)
    c=20*128+B("2.5")*(63+2*128)+50*20
    check(c+50*20<6000 and (128*c/rt).sqrt()<700)
    a=128*X**B("-.75")
    b=27*X**B("-1.05")
    cross=2*w*M
    dcross=2*(s*N+d*M)
    quad=M*M+(V+O)**2
    image=700/X+(cross*dcross/rt).sqrt()+6*quad+22*(
        b+h*J+t*M+M**B("1.6")*J**B(".4")+(V+O)**2)
    vert=a+cross+quad
    grad=6000*X**B("-1.25")+dcross+50*(s*J+M/X.sqrt()+quad)
    wave=200*(2*(s+M)*O+(V+O)**2)
    print("Low images",image,vert,grad,wave)
    check(image<M and vert<J and grad<N and wave<O)


def high():
    q=B("3.71")*(M+O)
    check(q<B(".00316") and rt*q*V<B("2e-8"))
    check(B(".011125")*32/B(17).sqrt()+B(".515")*B(".00425")*9<B(".13"))
    # Bounds for the exterior dipole induced by the compact reaction
    gap=R/2-2
    P=B(".13")/(B(".513")*B(17).sqrt()*gap)
    A=B(".13")/(B(".513")*gap)
    G=2*P/gap
    check(P<B("1e-7") and G<B("1e-12"))
    check(G+2*P/6500+50*A/31<B("5e-7"))
    check(B(".01")*pi.sqrt()*3000+rt*B(".00103")*4*(2*pi*R/4).sqrt()
          +B(".0001")+2*pi.sqrt()<100)
    check(rt*4/(R/4).sqrt()*B(".00103")+B(".00504")**2/rt<B("4e-5"))
    check(4/(R/2).sqrt()<B(".004") and R/162>6500)
    check(31/(50*B(17).sqrt())<B(".16"))
    # Initial cutoff energy and forty successive shells
    check(B(".00475")+B(".00425")*50/31+2*B(".00103")/6500+B("5e-7")<B(".02"))
    check(11*2/6500<B(".01"))
    Z=B(".02")
    for _ in range(40):
        stress=(B(".00504")/rt+rt*B(".00316"))*(Z+B("5e-7"))+(
            rt*B(".004")*(B(".16")*Z+B("1e-7"))+B("1.4e-13"))
        Z=B("71.01")*stress+11*(100/B(500000)**2+
            3*B("4e-5")/6500+B("1e-12")+B(".5")*Z/6500)
    print("Exterior high L2 and L4",Z+B("5e-7"))
    check(Z+B("5e-7")<V)


if __name__=="__main__":
    low()
    high()
