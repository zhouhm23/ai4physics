"""Scalar bounds for the coupled exterior completion of the low modes."""
from probe_bound import B,check


def low():
    k=34
    X=B(2)**k
    M=B('6e-4')
    J=B('.016')
    O=B('1e-7')
    V=B('5e-6')
    L=V
    pi=B.pi()
    def radial(p):
        return (2*pi*(2*X)**(2-2*p)/(2*p-2))**(1/p)
    def tail(p):
        return 4*((X)**(B('1.5')-p*B('1.5'))/(p*B('1.5')-B('1.5')))**(1/p)+2*radial(p)
    p=B(5)/3
    w=B('2.3')*X**B('-.125')
    h=3*X**B('-.35')
    t=B('.6')*X**B('-.3')
    sup=3/X.sqrt()
    # Pure wake remainder and Gaussian response
    def rad(p,l):
        return (2*pi*(2*X)**(2-p*l)/(p*l-2))**(1/p)
    def heat(p,l):
        return (X**(B('1.5')-p*l)/(p*l-B('1.5')))**(1/p)
    def vertical(p):
        return B('.4')*heat(p,1)+B('.212')*rad(p,1)
    four=B(4)
    check(B('1.322')*(4*pi/50)**B('-.375')*X**B('-.125')+vertical(four)<w)
    check(B('2.65')*heat(B(10),B('.5'))+vertical(B(10))<h)
    check(vertical(B(20)/7)<t and vertical(four)<X**B('-.5'))
    check(B('2.65')/X.sqrt()+1/X<sup)
    gradw=18*heat(four,1)+60*heat(four,B('1.5'))+rad(four,2)+w/X
    check(gradw<25*X**B('-.625') and 2*w*gradw<120*X**B('-.75'))
    check(50*(84*B('.02')*B(50)**(B(1)/7)+7*pi/3*B(50)**(-B(6)/7))**B('.35')/(2*pi)**B('.7')<22)
    a=tail(B(2))
    b=tail(p)
    g=22/X.sqrt()
    j=w*w
    check((j*120*X**B('-.75')/B(2).sqrt()).sqrt()<g)
    oscill=O
    # Mixed terms, including the vertical factors
    cross=2*w*M
    second=h*J+t*M
    quad=M**2+(V+oscill)**2
    low=M**B('1.6')*J**B('.4')+(V+oscill)*(L**B('.4')*V**B('.6')+O)
    N=B('5e-5')
    dcross=2*(sup*N+25*X**B('-.625')*M)
    mcross=(cross*dcross/B(2).sqrt()).sqrt()
    scross=sup*J+X**B('-.5')*M
    grad=120*X**B('-.75')+50*(a+quad+scross)+dcross
    m=g+mcross+6*(a+quad)+22*(b+second+low)
    vert=j+a+cross+quad
    wave=200*(2*(sup+M)*O+(V+O)**2)
    print("Low images",m,vert,grad,wave)
    check(m<M and vert<J and grad<N and wave<O)
    check(50*(2*(sup+M)*O+(V+O)**2)<B("1e-6"))


def high():
    R=B(2)**33
    rt=B(2).sqrt()
    check(1+B("3.75")/B(4).log()<B("3.71"))
    q=B("3.71")*B(".0006001")
    z=B("3.71e-7")
    check(q<B(".00223"))
    check(rt*q*B("5e-6")<B("2e-8") and z*z<B("1.4e-13"))
    check(B("16.2")*(B(".00001414")+B("5.11e-7")+B("2e-8")+z*z)
          +690*B(".0003")**2<B(".0003"))
    # Full-plane high-frequency multiplier bounds.
    check(50/(B(".4")*B(17).sqrt())<31 and 50/(B(".16")*17)<19)
    check(50/B(".113")<31**2 and 1/B(".113")<19)
    check(19/B(17)+B(".04")*31/B(17).sqrt()<B("1.43"))
    check(31**2+(B(50)*19/31)**2<44**2)
    check((B.pi()/2).sqrt()*31/50<1)
    check(B(281).sqrt()*B(".0003")<B(".00504"))
    # F includes the clipped feedback, as well as all the compact sources.
    check(2*B("4.1")*B(".00103")+B(".00504")**2+B(".000015")<B(".01"))
    check(71*(B(".00504")/rt+rt*(B(".002")+q))<B(".71"))
    loss=71*(B(".01")/2**22+z*z)+5000/R
    bound=loss/(1-B(".71"))/B(".63")
    print("Exterior high L2 and L4 bound",bound)
    check(bound<B("5e-6"))


if __name__=="__main__":
    low()
    high()
