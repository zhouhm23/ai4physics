"""Positive polynomial bounds for the second-order steady far field."""
from sympy import Rational as Q, symbols, Poly, expand
from flint import arb, ctx

ctx.prec=128
s,z=symbols("s z")  # x^(-1/2), absolute similarity variable


def check(ok):
    if not ok:
        raise ArithmeticError("tail bound")


def profile(power,a,b,c):
    # s**power times a function with bounds a,b,c on its first three jets
    return (s**power*a,
            s**(power+2)*(power*a+z*b)/2,
            4*s**(power+1)*b,
            s**(power+4)*(power*(power+2)*a+(2*power+3)*z*b+z*z*c)/4,
            16*s**(power+2)*c)


def product(f,g):
    a,x,y,u,v=f
    b,p,q,m,n=g
    return a*b,x*b+a*p,y*b+a*q,u*b+2*x*p+a*m,v*b+2*y*q+a*n


def plus(f,g):
    return tuple(a+b for a,b in zip(f,g))


def bound():
    nu=Q(1,50)
    pi=arb.pi()
    check(arb(7)/5/(2*pi)<arb(".224"))
    check(arb(49)/25/(4*(2*pi/50).sqrt())<arb("1.4"))
    check(arb(7)/5/(4*pi/50).sqrt()<3)
    check(arb(2).sqrt()<arb("1.42") and 2/pi.sqrt()<arb("1.13"))
    # One exp(-z^2) suppressed from each localized jet.
    A=Q(7,5)
    J1=A*Q(142,100)*(Q(57,100)+z)
    J2=A*Q(142,100)*(4*z*Q(57,100)+1+2*z*z+Q(113,100)*z)
    J3=A*Q(142,100)*((4+16*z*z)*Q(57,100)+6*z+4*z**3+
                         2*(1+2*z*z)*Q(113,100)+2*z*Q(113,100))
    E1=Q(113,100)
    E2=2*z*E1
    E3=(2+4*z*z)*E1
    V0=(2*A+z*J1)/2
    V1=(2*J1+A*E1+z*J2)/2
    V2=(3*J2+A*E2+z*J3)/2
    # Re (x+iy)^(-1/2) minus x^(-1/2), Taylor in y, 2 sqrt(nu)<.3
    D=(Q(3,8)*Q(9,100)*s**3*z*z,Q(15,16)*Q(9,100)*s**5*z*z,
       Q(3,4)*Q(3,10)*s**4*z,Q(105,32)*Q(9,100)*s**7*z*z,Q(3,4)*s**5)
    U=product(D,profile(1,4*A*E1,4*A*E2,4*A*E3))
    W=product(D,profile(2,A*z*E1/2,A*(E1+z*E2)/2,A*(2*E2+z*E3)/2))
    B=profile(2,4*J1,4*J2,4*J3)
    V=profile(3,V0,V1,V2)
    H=profile(1,3,6*z,6+12*z*z)
    K=profile(2,Q(45,100)*z,Q(45,100)*(1+2*z*z),Q(45,100)*(6*z+4*z**3))
    # Potential part P, cutoff E differentiated explicitly
    ex=profile(0,1,E1,E2)
    a=Q(224,1000)
    p=a*s**2+A*Q(9,40)*s**4*z
    q=a*Q(3,10)*s**3*z+A*s**3/2
    px=a*s**4+A*(Q(3,4)*s**5+s**3*ex[1]/2)
    py=a*s**4+A*(Q(3,4)*s**5+s**3*ex[2]/2)
    curl=A*(s**3*ex[1]/2+Q(9,40)*s**4*z*ex[2])
    lap=A*(s**3*(ex[3]+ex[4])/2+Q(3,2)*s**5*(ex[1]+ex[2]))
    # Non-potential part, its remainder beyond d K_heat, and total
    j,l=plus(B,U),plus(V,W)
    u,v=plus(H,j),plus(K,l)
    def linear(f):
        return f[1]+nu*(f[3]+f[4])
    common=nu*lap+u[0]*px+v[0]*py
    fx=(common+q*curl+nu*(H[3]+B[3])+linear(U)
        +(p+j[0])*u[1]+(q+l[0])*u[2]+H[0]*j[1]+K[0]*j[2])
    fy=(common+(1+p)*curl+nu*K[3]+linear(l)
        +(p+u[0])*v[1]+(q+v[0])*v[2])
    return Poly(fx+fy,s,z)


def integrate(poly,L):
    # r>=L^2, s sqrt(r) <= 1 + .3 z / L
    terms=0
    for (j,k),v in poly.terms():
        check(j>=5 and v>=0)
        terms+=v*z**k*(1+Q(3,10*L)*z)**j*Q(1,L)**(j-5)
    square=Poly(expand(terms**2),z)
    def moment(extra):
        total=arb(0)
        for (k,),v in square.terms():
            m=arb(k+extra+1)/2
            total+=arb(int(v.p))/int(v.q)*m.gamma()/(2*arb(2)**m)
        return (arb(".6")*total).sqrt()
    return moment(0),arb(".3")*moment(2)


if __name__=="__main__":
    F=bound()
    c,d=integrate(F,100)
    print("Angular constants",c,d)
    check(c<117 and d<38)
    check(c*4/3/(arb(3)/2).sqrt()<128)
    check(d*4/5*(2*arb.pi())**(arb(1)/10)*(arb(4)/7)**(arb(3)/5)<27)
