"""Joint energy and transfer on the first strip plus the second mean."""
from wide_data import B,check


def test():
    pi=B.pi()
    k=pi/50
    l=B(".06438")
    t=B(2).sqrt()
    H=B(32).sqrt()
    m,z,n=map(B,(".0089",".0057",".0115"))
    p,q=B(".022"),B(".0128")
    v,r=B(".00475"),B(".00103")
    f,g,j=map(B,(".00028",".00075",".061"))
    b=f+g
    w=(m*m+z*z).sqrt()
    W=p*w
    U=q*n
    L=B(".1285")
    E=L.exp()
    check(E*l*B(".3").sqrt()/pi<q)
    check((pi*(E**2-B(".128").exp())).sqrt()<B(".71"))
    check(B(".2914")**2+B(".024999")**2<B(".293")**2)
    check(B(".42")**2+B("2.29")**2<B("2.33")**2)
    check(B(".42")**2+B(".257")**2<B(".493")**2)
    C1=2*(B(".122")+B(".66")*b)*W+W**2
    C2=2*(B(".293")+B(".71")*b)*U+U**2
    Q=(B(".005")+B(".044")*B(".162")+B(".66")*b)*W+W**2/2
    Q+=(B(".025")+B(".044")*B(".389")+B(".71")*b)*U+U**2/2
    I=r**2+B("1e-15")
    Y=max((B(".061")+3*b)*l.sqrt()*w/2+B("1.36")*l.sqrt()*W+l.exp()*l*w*w/8,
          (B(".179")+3*b)*l.sqrt()*n/2+B("2.35")*l.sqrt()*U+E*l*n*n/8)+B(".000019")
    def show(name,value,cap):
        print(name,float(value),float(cap))
        check(value<cap)
    def row(a,d,c,e):
        return (B(a)*I+B(d)*Q+B(c)*C1+B(e)*C2)/k
    show("f",B(".0000054")+row(".355",".686",".046",".078"),f)
    show("g",B(".000134")+row(".936","1.321",".09",".158"),g)
    show("j",B(".018")+row("8.91","16.23","1.12","2")+4*f+
         (B("2.5")*b+B("2.2")*f+2*Y)/(2*k),j)
    show("force",k*row("1.13","1.89",".117",".188"),B(".00005"))
    a=B(".074")
    c=B(".052")
    s=B(".028")
    u=B(".040")
    force=p*(B(".005")*(2*g+j)+B(".122")*g+l*g*B("3.1")+b*B(".22"))
    both=t*b*p*w+force+B(".66")*b*b+B("1e-9")
    low=B(".000114")+both+B("5.17")*p*p*m+t*a*p*z+p*z*z/(t*pi.sqrt())+u*v*v/t+t*s*z*v
    osc=B(".0000175")+both+B("6.1")*p*p*z+t*a*p*m+2*c*2*p*v+u*v*v*H/t+t*s*H*z*v+t*p*m*z/pi.sqrt()
    show("mean",low,m/50)
    show("osc",osc,z/50)
    force=q*(B(".025")*(2*g+j)+B(".293")*g+L*g*B("2.33")+b*B(".493"))
    val=B(".000171")+t*b*U+force+B(".71")*b*b+B("1e-9")+B("3.53")*q*q*n+B(".09")*v*v/t
    show("second",val,n/50)
    rot=(1+B(".22")**2).sqrt()
    check(E*(L*((l/pi)**2/(2*pi)+l/(2*pi))).sqrt()<B(".045"))
    check(E*(L*((2*L/pi)**2/(2*pi)+2*L/(2*pi))).sqrt()<B(".09"))
    cross=rot*t*B(".045")*n
    damp=B(".005")-rot*t*s*(m+H*z)-cross**2/(4*(B(".0015")-cross))
    load=rot*(2*(B(".048")*q+B(".0042")*p)*z+H*p*z*z/pi.sqrt())
    check(damp>0)
    R=B(".0003")
    vals=[]
    for i in range(1000):
        x=B(i+1)/1000
        y=(1-(B(i)/1000)**2).sqrt()
        d=B("16.2")*(B(".00001414")+B("2.01e-8")+t*b*r*y)
        vals.append((d*x+333*R**2*2*x*x*y+load**2/(4*damp*R)).upper())
    show("high",max(vals),B(".000273"))
    check(cross<B(".0015"))

    check((pi*B("3.23")).sqrt()*(j+2*g)<B(".23"))
    check(26*pi.sqrt()*b<B(".048"))
    check((B(33).sqrt()*p*w*w/pi.sqrt()).sqrt()+(q*n*n/pi.sqrt()).sqrt()<B(".005"))
    extra=B("8.2")*(W+U)+B(".012")**2+5*B("1e-18")+b*(B(".048")+2*(r+W+U+B("1e-15")))
    check(extra<B(".0035"))
    check(B(".00932")+B(".0035")+B(".002")+B(".025")**2+
          2*B(".025")*(B(".00504")+B("4e-9"))<B(".02"))


if __name__=="__main__":
    test()
    import core_curl as c
    from axis_wake import center,evaluate
    c.d=B("-1.31632789",".00005")
    c.A=c.d*c.d/(4*(2*c.pi*c.nu).sqrt())
    c.test(96)
    evaluate(96,B("1.15"))
    center(48)
