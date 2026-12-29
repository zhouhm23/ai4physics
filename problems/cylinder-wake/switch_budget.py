from wide_data import B, check


def bound():
    k=B.pi()/50
    l=B(".06438")
    e=l.exp()
    p=B(".022")
    t=B(2).sqrt()
    h=B(32).sqrt()
    m=B(".0085")
    z=B(".0047")
    w=B(".0098")
    v=B(".00475")
    r=B(".00103")
    f=B(".000084")
    g=B(".00029")
    j=B(".035")
    b=f+g
    s=B(".028")
    u=B(".040")
    check(m*m+z*z<w*w)
    check(e*l/B.pi()<p)
    for a,d0 in [(l,s),(2*l,u)]:
        check(e*(l*((a/B.pi())**2/(2*B.pi())+a/(2*B.pi()))).sqrt()<d0)
    W=w*p
    C=2*(B(".122")+B(".66")*b)*W+W**2
    Q=(B(".005")+B(".044")*B(".162")+B(".66")*b)*W+W**2/2
    tr=(B("2e-18")).sqrt()
    check(r*v+45*tr<B(".000019"))
    check(2*(r*v*B("3.5")*16).sqrt()+45*tr*10000<B(".04"))
    J=r**2+B("1e-15")
    A=(B(".061")+3*b)*l.sqrt()*w/2+B("1.36")*l.sqrt()*W+e*l*w**2/8+B(".000019")
    def show(name,value,cap):
        print(name,float(value),float(cap))
        check(value<cap)
    def row(a,d,c):
        return (B(a)*J+B(d)*Q+B(c)*C)/k
    show("f",B(".0000054")+row(".355",".686",".046"),f)
    show("g",B(".000134")+row(".936","1.321",".09"),g)
    show("j",B(".018")+row("8.91","16.23","1.12")+4*f+
         (B("2.5")*b+B("2.2")*f+2*A)/(2*k),j)
    show("force",k*row("1.13","1.89",".117"),B(".0000125"))
    forcing=p*(B(".005")*(2*g+j)+B(".122")*g+l*g*B("3.1")+b*B(".22"))
    print("forcing",float(forcing))
    # cross b self plus A
    both=t*b*p*w+forcing+B(".66")*b*b+B("1e-9")
    C0=B(".074")
    C1=B(".052")
    strain=B("5.17")*p*p
    cross=t*C0*p
    low=B(".000114")+both+strain*m+cross*z+p*z*z/(t*B.pi().sqrt())+u*v*v/t+t*s*z*v
    osc=B(".0000175")+both+B("6.1")*p*p*z+cross*m+2*C1*2*p*v+u*v*v*h/t+t*s*h*z*v+t*p*m*z/B.pi().sqrt()
    show("mean",low,m/50)
    show("osc",osc,z/50)
    damping=B(".005")-(1+B(".22")**2).sqrt()*t*s*(m+h*z)
    load=(1+B(".22")**2).sqrt()*(2*C1*p*z+h*p*z*z/B.pi().sqrt())
    E=B(".0003")
    check(damping>0)
    cost=load**2/(4*damping*E)
    print("high",float(cost))
    d=B("16.2")*(B(".00001414")+B("2.01e-8")+t*b*r)
    vals=[]
    for i in range(1000):
        a=B(i+1)/1000
        y=(1-(B(i)/1000)**2).sqrt()
        vals.append((d*a+552*E**2*a*2*a*y+cost).upper())
    show("high",max(vals),E)
    # Difference normalized as in wide_graph, with a new strip radius
    dw=B("8.5")
    df=B(".12")
    dg=B(".26")
    dj=B("18")
    db=df+dg
    C=2*(B(".122")+B(".66")*b+W)*p*dw+2*B(".66")*db*W
    Q=(B(".005")+B(".044")*B(".162")+B(".66")*b+W)*p*dw+B(".66")*db*W
    J=2*r*B("3.5")+B("1e-11")
    A=(B(".061")+3*b+e*l.sqrt()*w/2)*l.sqrt()*dw/2+3*db*l.sqrt()*w/2+B("1.36")*l.sqrt()*p*dw+B(".04")
    show("df",row(".355",".686",".046"),df)
    show("dg",row(".936","1.321",".09"),dg)
    show("dj",row("8.91","16.23","1.12")+4*df+
         (B("2.5")*db+B("2.2")*df+2*A)/(2*k),dj)
    dwv=t*s*h*dw*v
    dww=t*(m+h*z)*p*dw/B.pi().sqrt()
    dbw=t*p*(b*dw+db*w)
    du=p*(B(".005")*(2*dg+dj)+B(".122")*dg+l*dg*B("3.1")+db*B(".22"))
    dlow=(B("6.1")*p*p*dw+2*C1*2*p*16+t*u*v*16*B(33).sqrt()
          +dwv+t*s*h*z*16+dww+dbw+du+t*B(".66")*db*b+B(".0001"))
    show("dstrip",dlow,dw/50)
    dh=(1+B(".22")**2).sqrt()*(2*C1*p*dw+dwv+dww)
    high=B(".838")+B("16.2")*t*(b*B("3.5")+db*r)+dh**2/(4*damping)
    # Rectangles of streamwise width 20, with their simultaneous mean solve
    q=B(".000055")
    dq=B(".38")
    L=B("6.37")
    emb=(L/B.pi().sqrt()).sqrt()
    eps=B("3e-8")
    show("mean images",B(".000002")*L**2*q+16*E**2/t+eps,q/50)
    show("difference",B(".000002")*L**2*dq+16*E*t+B(".5")*q*emb**2*dq+eps,dq/50)
    show("high joint",max(vals)+B("16.2")*t*emb*q*4*E,E)
    show("dhigh",high+B(".00004")+B("16.2")*t*emb*4*(q+E*dq),B(1))


if __name__=="__main__":
    bound()
