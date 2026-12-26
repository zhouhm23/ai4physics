"""Scalar checks for finite codimension closure of the annulus interfaces."""
from wide_annuli import B,check,X,M,N,O,J,V,pi,rt


def verify():
    h=B("1e-22")
    e=2*h
    k=B("3e-12")
    r=4*X
    check((2*9*9*8*X+1000)*e<k)
    check(((33/B(2)).sqrt()*9*e*2).sqrt()<B("1.3e-10"))
    # Polar cells, trace conditions and auxiliary linear functionals
    check(66*(r/h+1)*(2*pi*r/h+1)+66*(2*(4/h+1)+1)+10**7<10**64)
    size=(pi*r*r)**B(".25")
    check(size<8000 and (pi*r*r)**B(".1")<40)
    check((M+O)*size/2<5 and B(".00316")*size<26)
    check(N+B("1e-6")+212*5/X<B(".0005"))
    s=B("1.3e-10")
    old=B(".00504")+B(".00316")+B(".00045")
    check(((33/B(2)).sqrt()*B(".00096")*B(".007")**2).sqrt()<B(".00045"))
    check(2*old*s+s*s+2*B("4.1")*9*e<B("3e-12"))
    check(2*(M+O+V)*s+s*s+8*9*e/X.sqrt()+k<B("4e-12"))
    check(B("9.117e-8")+200*B("4e-12")<O)
    check(B(".000811")+(6+22*40)*B("4e-12")<M)
    check(B(".001425")+B("4e-12")<J)
    check(B(".000173")+50*B("4e-12")<N)
    # Low and high outward inequalities
    y=B(".00103")+B(".00096")*B(".007")+9*e
    core=2*B("4.1")*y+(old+s)**2+2*e
    other=2*B("2.6")*X**B("-.125")*(M+O)+(M+O+B(".00504")+s)**2+B(".000002")
    print("Inner sphere cost",core+other+B(".0001"))
    check(core+other+B(".0001")<B(".02"))
    check(B("16.2")*(B(".00001414")+B("5.11e-7")+B("2e-8")+B("1.4e-13")+B("3e-12"))
          +690*B(".0003")**2<B(".0003"))
    # The exterior recurrence with the extra distributed stress.
    Z=B(".02")
    for _ in range(40):
        stress=(B(".00504")/rt+rt*B(".00316"))*(Z+B("5e-7"))+(
            rt*B(".004")*(B(".16")*Z+B("1e-7"))+B("4e-12"))
        Z=B("71.01")*stress+11*(100/B(500000)**2+
            3*B("4e-5")/6500+B("1e-12")+B(".5")*Z/6500)
    print("High exterior norm",Z+B("5e-7"))
    check(Z+B("5e-7")<V)


if __name__=="__main__":
    verify()
