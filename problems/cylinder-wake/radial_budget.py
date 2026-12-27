"""Ball and difference tests for the continuously matched mean dipole."""
from wide_radial import B,check

pi=B.pi()
rt=B(2).sqrt()
H=B(".065")
L=B(".003")
k=pi/50
b=B(".007")
c=B(".00475")
rho=B(".00103")
P=B(".00096")
r=B(".000162")
z=B("3e-11")


def update(linear):
    g=B(".03") if linear else B(".00015")
    F=H*g
    rv=F+g
    u=B(".034")*(2*pi).sqrt()
    U=3*(2*pi).sqrt()
    w=L.sqrt()*b
    v=H.sqrt()*c
    # Unscaled trace norms on the x cylinder
    if linear:
        a=z*10000
        dw=L.sqrt()*12
        dv=H.sqrt()*16
        # mixed radial correction times wall/annulus corrections
        wide=2*(U+r*(2*pi).sqrt()+z)*a+2*rv*(2*pi).sqrt()*z+2*v*dv
        thin=2*((u+w+z)*dw+(a+rv*(2*pi).sqrt())*w)
        drift=B(0)
    else:
        wide=(2*U+z)*z+v*v
        thin=(2*(u+z)+w)*w
        drift=B(".001")
    # A and B are coefficients of test profile derivatives
    A=B(".066")*F+B(".96")*rv+H.exp()*wide+4*k*g+drift
    Q=(B(".96")*F+B(".066")*rv+H.exp()*wide)/2
    C=L.exp()*thin
    slope=(H*A/2+2*Q+2*C+L*C)/k
    change=(H**2*A/8+H*Q/2+L*C/2+H*L*C/2)/k
    print("difference" if linear else "offset",slope,change)
    if linear:
        check(slope<4 and change<g)
    else:
        check(B(".018")+slope<B(".024") and B(".000113")+change<g)
        check(B("8e-8")+H*change<B("1.5e-6"))


def budget():
    v=2*H*(2*H).exp()*2*c/pi
    check(v<B(".00045"))
    check((pi*H*(B(".025")**2+B(".003")**2)).sqrt()<B(".012"))
    extra=rt*r*v
    check(extra<B("1.04e-7"))
    check(B("16.2")*(B(".00001414")+B("5.11e-7")+B("2e-8")+B("4e-12")+extra)
          +552*B(".0003")**2<B(".0003"))
    check(B(".22")/(rt*B(".004")*B(".005").sqrt())<552)
    wall=(B("1e-9")+P*B(".12")+rt*B(".034")*(
        P*b+2*P*c+B(".138")*B(".000073"))+
        B(33).sqrt()*rho*c/2+B(66).sqrt()*B(".00121")*b*c)
    check(wall+B("1e-9")<B(".00014"))
    # Broad force, first cell and Hermite extension
    J=B(".00001")
    m=B(".00016")
    core=H*(B('1.5')*(B(".066")*J+B(".96")*m)+6*(B(".96")*J+B(".066")*m))
    ext=H*14*(B(".0000015")+B(".000037"))*8
    force=core+ext+4*k*2*H*11*J+8*(2*B(".034")*B(".138")*P*b+(P*b)**2)
    print("broad cost",force+B(".000008"))
    check(force+B(".000008")<B(".0009"))
    check(B(".838")+B("16.2")*rt*(r*B("3.5")+B(".05")*rho)<1)
    check(B(".105")+rt*(r*P*12+B(".05")*(P*b+B(".034")*B(".138")))<B(".24"))


if __name__=="__main__":
    update(False)
    update(True)
    budget()
