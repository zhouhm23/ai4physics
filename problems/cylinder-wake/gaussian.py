"""Lower the exterior threshold via a streamwise Gaussian stress."""
from far import B, check, verify, constants


def refine(k=37, dipoles=False):
    X=B(2)**k
    M=B('2.05e-4')
    J=B('.0095')
    O=B('2e-9')
    E=B('6e-8')
    V=B(337).sqrt()*E
    L=3*E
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
    eps=B('1e-9')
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
    # Optional nonzero force harmonics, see lift.md
    D2=B('3.2e-8') if dipoles else B(0)
    D4=B('1e-11') if dipoles else B(0)
    oscill=O+D4
    # Mixed terms, including the vertical factors
    cross=2*w*M
    second=h*J+t*M
    quad=M**2+(V+oscill)**2
    low=M**B('1.6')*J**B('.4')+(V+oscill)*(L**B('.4')*V**B('.6')+O+D2**B('.4')*D4**B('.6'))
    N=B('4e-5')
    dcross=2*(sup*N+25*X**B('-.625')*M)
    mcross=(cross*dcross/B(2).sqrt()).sqrt()
    scross=sup*J+X**B('-.5')*M
    grad=120*X**B('-.75')+50*(a+quad+scross)+dcross
    m=g+mcross+6*(a+quad)+22*(b+second+low)
    vert=j+a+cross+quad
    dm=2*eps*m+mcross+12*quad+22*(second+2*low)
    dj=2*eps*vert+cross+2*quad
    check(m<M and vert<J and grad<N)
    check(dm<M*B('.6') and dj<J*B('.6') and 2*grad<N*B('.6'))
    print("R=2^",k+2,"relative images, differences and gradient image",*[round(float(y),5) for y in [m/M,vert/J,dm/M,dj/J,grad/N]])
    wave=200*(2*(sup*(O+D2)+M*oscill)+(V+oscill)**2)+800*18*B('6.1e-10')*O
    extra=3*V*(M+oscill)+(B('1.5')*oscill)**2+2*B('1e-8')*L
    check(B('.71')*E+24*extra<E and B('.05')*E+48*extra<B('.6')*E)
    check(2*wave<B('.6')*O)
if __name__=="__main__":
    verify()
    constants()
    refine()
