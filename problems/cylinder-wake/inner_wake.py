from core_curl import cell,B,check,pi,rt


def evaluate(N,lam):
    w=B(8)/N
    total=B(0)
    vmax=[B(0)]*5
    lo=B(1)
    for i in range(N):
        x=500+250*B(2*i+1,1)/N
        a=b=t=r=k=err=B(0)
        for j in range(N):
            y=2+w*B(2*j+1,1)/2
            g,*v=cell(x,y,lam)
            vmax=[max(c,d.abs_upper()) for c,d in zip(vmax,v)]
            lo=min(lo,(v[1]+v[2]).lower())
            z=g.mid()
            err+=g.rad()*(((y-2)*(10-y)/8)**3/3).abs_upper().sqrt()*w
            # Integrate squared double primitive and moments
            u=a+b*w/2+z*w*w/6
            r+=u*w
            k+=(u*(w*(2*j+1)/2-4)+(b+z*w/2)*w*w/12)*w
            t+=(u*u+(b+z*w/2)**2*w*w/12+z*z*w**4/720)*w
            a+=b*w+z*w*w/2
            b+=z*w
        total+=((t-r*r/8-3*k*k/128).abs_upper().sqrt()+err)**2
    dual=(total*1000/N).sqrt()
    print("dual",dual)
    print("maxima",vmax,"shear min",lo)


    check(dual<B("1.75e-5"))
    xx,xy,yx,u,v=vmax
    check(xx<B(".000101") and xy+yx<B(".0171") and lo>B(".0039"))
    check(u+v<B(".115"))


def budget():
    from core_curl import test,budget as previous
    test(96)
    previous()
    R=B(".0003")
    L=B("1.4")
    p=B(".0056")
    eps=B(".002")
    C=(L/pi.sqrt()).sqrt()
    t=B(".22")
    q=R/B(".004").sqrt()
    check(B(".3")*64/pi**2<L**2)
    check(1/(2*(B("3.55")*B("3.34")).sqrt())<B(".147"))
    D=B(".000101")*L**2+64/pi**2*(B(".0105")/(8*rt)+B(".0066")*B(".147"))
    check(D<B(".01251"))
    check(t*t*B("1.115")**2/(4*B(".011"))+B(".03")<B("1.83"))
    f=(B("1.75e-5")**2+B("7.8e-6")**2).sqrt()
    steady=f+(8+C*C/(2*rt*eps))*R**2+B("1e-9")+D*p
    print("steady",steady,p/50)
    check(steady<B(".00010249") and steady<p/50)
    c=B(".02")-eps-D-C*C*p/(2*rt)-t*B(8).sqrt()*C*C*q
    m=t*B(66).sqrt()*C*4*R
    a=B(".005")-m*m/(4*c)
    check(c>0 and a>0)
    cost=(R*B(".0002822")+B("4e-8")*q+B("4e-9")*R+B("1e-9")*R/eps.sqrt()
          +8*R**2*p+(t*rt*C*p*4*R)**2/(4*a))
    print("oscillating",c,a,cost)
    check(cost<B("9e-8"))
    W=C*(p+B(33)**B(".25")*R/eps.sqrt())
    U=B(".025")
    check(B(".02156")**4+W**4<U**4)
    h=B("1e-18")
    S=B("4e-9")
    check(9*h*L+2*B("1.115")*h+S*S+2*S*(U+B(".00504"))<B("1e-9"))
    check(B("16.2")*2*S*U<B("4e-9"))
    inc=U*U+2*U*(B(".00504")+S)
    check(B(".00932")+B(".004")+2*h+inc<B(".02"))
    check(B(".0001")+B(".00504")**2+2*B("4.1")*B(".00103")+inc<B(".01"))
    check((9*L+B("1.115")+B(".018")*L)*(p+R/eps.sqrt())<1)


if __name__=="__main__":
    evaluate(96,B("1.15"))
    budget()
