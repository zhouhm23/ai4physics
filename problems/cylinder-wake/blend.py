"""Analytic second profile from the outer spline shell onwards."""
from wide_data import B,check
from math import comb


def shell():
    R=B(240)
    b=B(".08").sqrt()
    A=B("1.23")
    root=B(2).sqrt()
    pi=B.pi()
    # Stream and Cartesian derivatives, potential and localized parts
    f0=B(0)
    f1=B(0)
    f2=B(0)
    for i in range(1000):
        z=B(i).union(B(i+1))/100
        s=(1+B(".02")*z).upper()/R.sqrt()
        G=(-z*z).exp()
        E=z.erf()
        p=2*G/pi.sqrt()
        q=-2*z*p
        F=A*(E-(root*z).erf()+G*E/root)
        d=A*(p-root*(G*G/pi.sqrt()+z*G*E))
        dd=A*(q-root*((1-2*z*z)*G*E-2*z*G*G/pi.sqrt()))
        # s F
        u=s*abs(F)
        x=s**3*abs(F+z*d)/2
        y=s**2*abs(d)/b
        xx=s**5*abs(3*F+5*z*d+z*z*dd)/4
        xy=s**4*abs(2*d+z*dd)/(2*b)
        yy=s**3*abs(dd)/b**2
        # erf derivatives
        ex=s**2*z*p/2
        ey=s*p/b
        exx=s**4*abs(3*z*p+z*z*q)/4
        exy=s**3*abs(p+z*q)/(2*b)
        eyy=s**2*abs(q)/b**2
        e1=ex+ey
        e2=exx+2*exy+eyy
        f0=max(f0,u.upper())
        f1=max(f1,(x+y+A*e1/R.sqrt()).upper())
        f2=max(f2,(xx+2*xy+yy+A*(e2+e1/R)/R.sqrt()).upper())
    val=f0+A/R.sqrt()
    grad=f1+A/(2*R**B("1.5"))
    lap=f2+2*A/R**B("2.5")
    v=B("1.7")*(grad+3*val/R)
    w=B("1.7")*(lap+6*grad/R+17*val/R**2)
    cost=B("1.079")+B("1.22")*(B(".11")+w)+B(".75625")*((B("1.4")+v)**2-B("1.20")**2)
    print("profile",*[float(z) for z in (f0,f1,f2,val,grad,lap,v,w,cost)])
    check(min(f0,f1,f2)>B("1e-20"))
    check(cost<B("1.73"))
    check(v<B(".048") and w<B(".014"))
    check(4/B(3000).sqrt()+B(".001")<B(".08"))


def downstream():
    # L2 of velocity of A (s-phi) erf(z) with A and lambda included
    total=B(0)
    top=B(0)
    for i in range(100):
        x=B(500+5*i)
        for j in range(80):
            y=B(2)+B(j+1)/10
            z=(y-B(".1"))/(B(".08")*(x+5)).sqrt()
            D=3*y*y/8/x**B("2.5")
            Dx=15*y*y/16/x**B("3.5")
            Dy=3*y/4/x**B("2.5")
            ex=B(".5")/x
            ey=B("1.13")*(-z*z).exp()/(B(".08")*x).sqrt()
            e=B("2.1")*((Dx+D*ex)**2+(Dy+D*ey)**2).sqrt()
            total+=e**2/2
            top=max(top,e.upper())
    norm=total.sqrt()
    # Cross term with the old profile
    err=(B(".271")+18*B(".024")*B("1.7"))*norm+B(".38")*norm**2
    print("downstream",norm,top,err)
    check(err<B(".000068"))


def windows():
    b=B(".08").sqrt()
    s=1/B(480).sqrt()
    # All expressions below have the common factor exp(-z^2)
    # removed, and are positive polynomials in z of degree <=4.
    z=B("22.5").sqrt()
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
    # square integral of exp(-0.9*(z^2-22.5)) over both sets of rectangles
    factor=(-B("22.5")).exp()*(2*540*B(".08")*1020/108).sqrt()
    err=(B("2.03")*vel+B(".02")*grad)*factor
    print("window coefficients",vel,grad,err)
    check(err<B("2e-8"))
    check(B("1.32")/(2*B.pi()*480**2)+2*B("2.1")*t**5+grad*(-B("22.5")).exp()<B(".000002"))


if __name__=="__main__":
    shell()
    downstream()
    windows()
