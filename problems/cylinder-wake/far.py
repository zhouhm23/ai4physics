"""Scalar bounds for the nonlinear exterior closure with a noncompact wake."""
from wake_band import B, check, verify


def constants():
    r=B(2)**88
    pi=B.pi()
    # Outside the splice
    x=B('17.5')
    check(1+B('1.322')*(B('.3')/x+1/(70*pi))<B('1.04'))
    check(B('1.322')*(B('6.1')/x+2/x**B('1.5')+1/x**2+2/(70*pi*35))<B('.6'))
    check(B('1.04')**2*125/144+B('.6')<B('2.28'))
    check(100*B(20)**15*B(-400).exp()<1)
    # Far fields for either allowed force or differences per relative distance.
    def radial(p,l):
        return (2*pi*r**(2-p*l)/(p*l-2))**(1/p)
    def heat(p,l):
        return ((r/2)**(B('1.5')-p*l)/(p*l-B('1.5')))**(1/p)
    def vertical(p):
        return B('1.322')*(heat(p,1)+radial(p,4)+radial(p,1)/(2*pi))
    four=B(4)
    check(B('1.322')*((4*pi/50)**(-B('.375'))*(r/2)**(-B('.125'))+radial(four,4))
          +vertical(four)<B('.0013'))
    check(vertical(B('2.5'))<B('5e-6') and vertical(four)<B('1e-7'))
    check(B('1.322')*(10*heat(B(2),B('1.5'))+radial(B(2),4))/50<B('1e-16'))
    check(B('1.322')*(2/(r/2).sqrt()+4/r)<B('1e-7'))
    # Whole-plane inverse at fixed central frequency
    check(50*B(24)**B('.4')*(2*pi)**(-B('.8'))<50)
    check((50/B(2).sqrt()).sqrt()<6 and B(6)**B('.4')<3)
    check((2*pi)**B('.25')*B(200*50).sqrt()<200)
    check((2*pi)**B('.25')*B(800*200).sqrt()<800)
    E=B('6e-8')
    G=B('2e-11')
    drift=B('6.1e-10')
    osc=B('1e-9')
    M=B('2.5e-5')
    vert=B('1e-5')
    v=337**B('.5')*E
    unit=3*E
    # Quadratic image bounds; all product differences cost at most twice.
    w=B('.0013')+M
    a=w*w+(v+osc)**2+B('1e-16')
    b=w*(vert+B('5e-6'))+(v+osc)*(unit**B('.6')*v**B('.4')+osc)
    c=w*(M+B('1e-7'))+(v+osc)**2
    image=6*a+50*b+50*c
    wave=200*(2*(B('1e-7')+M)*osc+(v+osc)**2)+800*18*drift*osc
    print("Mean L4, vertical L2.5, oscillatory images",image,3*a,wave)
    check(image<M and 3*a<vert and wave<osc)
    # Difference estimates: remove constant wake in the mean products.
    dw=M+B('1e-10')
    da=2*w*dw+2*(v+osc)**2+B('1e-16')
    db=dw*(vert+B('5e-6'))+w*(vert+B('1e-11'))+2*(v+osc)*(unit**B('.6')*v**B('.4')+osc)
    dc=dw*(M+B('1e-7'))+w*dw+2*(v+osc)**2
    check(6*da+50*db+50*dc<M*B('.6') and 3*da<vert*B('.6'))
    check(2*wave<osc*B('.6'))
    check(200*2*unit**2<B('1e-9')*B('.6'))
    # Feedback of whole-plane solution into the bridge rows.
    check(1+2*B('1.875')/B(2**18).log()<B('1.5'))
    extra=2*v*B('1.5')*(M+osc)+(B('1.5')*osc)**2+2*B('1e-8')*unit
    check(B('.71')*E+24*extra<E)
    check(B('.05')*E+48*extra<B('.6')*E)
    print("Exterior closure: all relative rows < .6")


if __name__=='__main__':
    verify()
    constants()
