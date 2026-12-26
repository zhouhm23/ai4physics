"""Quantitative uniqueness of the infinite response for fixed low coordinates."""
from wide_annuli import B,check,pi,rt,X,M,N,J,O,V


def verify():
    # Finite-coordinate perturbations, including the outer annular lift
    b=B(".007")
    c=B(".00475")
    e=B("2e-22")
    p=B("1e-7")
    j=B("1e-9")+rt*p*B(".00866")
    check(j<B("2.3e-9"))
    check(B("16.2")*(B(".00001414")+B("5.11e-7")+B("2e-8")+B("4e-12")+j)
          +690*B(".0003")**2<B(".0003"))
    check(B("9.117e-8")+200*B("6e-12")+800*B("1e-12")<O)
    Z=B(".02")
    for _ in range(40):
        stress=(B(".00504")/rt+rt*B(".00316"))*(Z+B("5e-7"))+(
            rt*B(".004")*(B(".16")*Z+B("1e-7"))+B("2.31e-9"))
        Z=B("71.01")*stress+11*(100/B(500000)**2+
            3*B("4e-5")/6500+B("1e-12")+B(".5")*Z/6500)
    print("Exterior bound",Z+B("5e-7"))
    check(Z+B("5e-7")<V)
    # Difference normalized in the maximum metric
    alpha=B(".004")
    beta=B(".005")
    t=B(".22")
    check((6+4*rt).sqrt()/(4*(alpha*beta).sqrt())<191)
    check(1/(2*(pi*17*alpha*beta).sqrt())<16)
    check(B("3.71")*(M+B(32).sqrt()*O)<B(".00316"))
    check(N+B(32).sqrt()*B("1e-6")+212*5/X<B(".0005"))
    check((M+B(32).sqrt()*O)*4000<5)
    DA=B("1.3e-6")
    dw=12
    H=B(".00096")
    # high nonlinear self interaction
    selfterm=(B(".5")+t*rt)*191*B(".0003")/alpha.sqrt()
    fixed=B(".5")*B(".0005")*16+t*rt*B(".00316")*4/alpha.sqrt()
    fixed+=B("16.2")*(B(66).sqrt()*B(".00121")*b*16+
                       rt*(p+B("1.3e-10"))*14)
    wall=(rt*B(".0051")*H+B(33).sqrt()*H*b+B(66).sqrt()*B(".00121")*c)*dw
    other=rt*(B("7.42")*(V+B("3.71")*O)+DA*B(".00866")+
              (B("7.42")+B(".76"))*(p+B("1.3e-10"))+B("4.1")*9*e*10000)
    high=selfterm+fixed+B("16.2")*(wall+other)
    W=rt*B(".034")*(H*dw+2*H*16)+B(33).sqrt()*H*b*dw+rt*B(".00504")*14
    W+=B(66).sqrt()*B(".00121")*(b*16+c*dw)+B(".0001")
    print("High and strip ratios",high,W/(B(".02")*dw))
    check(high<1 and W<B(".02")*dw)
    # full plane response difference
    w=B("2.6")*X**B("-.125")
    h=B("3.5")*X**B("-.35")
    l=B("1.2")*X**B("-.3")
    s=4/X.sqrt()
    d=55*X**B("-.625")
    C=2*w
    D=2*(s+d)
    extra=B("3e-8")+2*(M+O+V)*DA+2*(B("1.31e-10"))*16+2*s*9*e*10000
    check(extra<B("4e-8"))
    Q=2*M+2*(V+O)*15+extra
    T=M+M**B(".6")*J**B(".4")+2*(V+O)*15+40*extra
    Y=2*(s+M)+2*O+2*(V+O)*15+extra
    images=[(C*D/rt).sqrt()+6*Q+22*(h+l+T),C+Q,D+50*(s+1/X.sqrt()+Q),200*Y]
    print("Plane ratios",*[float(v) for v in images])
    check(all(v<1 for v in images))


if __name__=="__main__":
    verify()
