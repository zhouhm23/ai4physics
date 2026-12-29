"""Joint energy test for the full low modes off the wake."""
from wide_data import B,check
from outer_budget import bound


def verify():
    check(window_error("22.5",1200)+window_error("30",2**19)<B("2e-8"))
    L=B("6.37")
    R=B(".0003")
    eps=B(".004")
    t=B(".22")
    C=(L/B.pi().sqrt()).sqrt()
    q=R/eps.sqrt()
    a=B(".005")
    c=B(".02")-eps-B(".000003")*L**2-t*q*B(8).sqrt()*C**2
    m=t*B(66).sqrt()*C*4*R
    print("joint form",a,c,m)
    check(c>0 and 4*a*c>m*m)
    check(B(".22")**2*B("1.01")**2/(4*B(".011"))+B(".00001")<B("1.83"))
    U=B(33)**B(".25")*C*q
    print("L4",U)
    inc=U*U+2*U*(B(".00504")+B("4e-9"))
    extra=B("8.2")*B(".022")*B(".0098")+B(".012")**2+B("2e-18")+B(".000374")*(B(".018")+2*B(".0013"))
    check(extra<B(".002"))
    check(B(".00932")+extra+B(".002")+inc<B(".02"))
    check(B(".0001")+B(".00504")**2+2*B("4.1")*B(".00103")+inc<B(".01"))
    h=B("1e-18")
    S=B("4e-9")
    check(20/B.pi()<L)
    check(B("2e-8")+9*h*L+2*B("1.01")*h+S*S+2*S*(U+B(".00504"))<B("4e-8"))
    check(B("16.2")*2*S*U<B("3e-9"))
    mixed=B(33).sqrt()*L*q*(L*q+2*B(".00103")+4*h)
    check(mixed<B(".006"))
    check(B(".01")*B.pi().sqrt()*3000+2*B.pi().sqrt()+
          B(2).sqrt()*B(".00103")*4*(2*B.pi()*2**19).sqrt()+
          B(".0001")+mixed+B("1e-9")*B.pi().sqrt()*2**19<100)
    other=B("4e-8")*q+B("3e-9")*R
    check(B(".000292")*R+other<R**2)


def window_error(z2,rmax):
    b=B(".08").sqrt()
    # All expressions below have the common factor exp(-z^2)
    # removed, and are positive polynomials in z of degree <=9.
    z=B(z2).sqrt()
    s=(1+B(".014")*z)/B(480).sqrt()
    F=B("2.5")
    d=B("2.5")+B("1.75")*z
    dd=2+5*z+4*z*z
    p=B("1.13")
    q=2*z*p
    ex=s**2*z*p/2
    ey=s*p/b
    exx=s**4*(3*z*p+z*z*q)/4
    exy=s**3*(p+z*q)/(2*b)
    eyy=s**2*q/b**2
    t=1/B(480).sqrt()
    vel=(s**3*(F+z*d)/2+s*s*d/b+
         B("1.23")*(t*(ex+ey)+t**3/2))
    grad=(s**5*(3*F+5*z*d+z*z*dd)/4+s**4*(2*d+z*dd)/b+s**3*dd/b**2+
          B("1.23")*(t*(exx+2*exy+eyy)+t**3*(ex+ey)+2*t**5))
    # heat velocity follows from the first stream erf/2
    vel=B("1.7")*vel+B(".66")*(ex+ey)
    grad=B("1.7")*grad+B(".66")*(exx+2*exy+eyy)
    # square integral of exp(-0.8*(z^2-z2)) over the two sides
    factor=(-B(z2)).exp()*(2*rmax*(B(".08")*rmax).sqrt()/(B("3.2")*z)).sqrt()
    err=(B("2.03")*vel+B(".02")*grad)*factor
    check((vel*(-B(z2)).exp()+B("1.32")/(2*B.pi()*480)+B("2.1")*t**3/2)<B(".01"))
    print("window coefficients",vel,grad,err)
    check(err<B("2e-8"))
    check(B(2).sqrt()*B("1.32")/(2*B.pi()*480**2)+2*B("2.1")*t**5+grad*(-B(z2)).exp()<B(".000003"))
    return err


if __name__=="__main__":
    bound()
    verify()
