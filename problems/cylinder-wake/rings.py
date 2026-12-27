"""Trace-only constraints and the annular cutoff error."""
from wide_data import data,check,B
from wide_annuli import X,M,O,V


def check_bounds():
    x,t,y,core,shell=data()
    for table in (core,shell):
        check(max(abs(z).upper() for u in table for row in u for z in row)<2)
    check(min(b-a for a,b in zip(x,x[1:]))>B(".01"))
    h=B("1e-18")
    n=4*X/h
    check(66*(n+4)*(2*n+5)<10**54)
    # Centred gradient-one test, radial annulus 2X to 4X
    p=12
    q=4*p
    norm=1+2*p+2*q
    time=9*(2*p+3*q)*h
    transport=2+norm
    lap=2*(2+3*h/X)+2+2*2*p+3*p+12*q
    visc=lap+2+3*p
    check(time+transport+B(".02")*visc/X<1000)
    # size of the stream cutoff and the compact reaction
    s=B("4e-9")
    check((B(33).sqrt()/B.pi().sqrt()*2*h*2).sqrt()<s)
    check((2*(M+O+V)*s+s*s+8*2*h/X.sqrt()+1000*h)<B("8e-12"))
    check(B("9.117e-8")+200*B("8e-12")<O)
    check(B(".00081054")+886*B("8e-12")<M)
    # volume and line errors of the background
    nu=B(".02")
    check(8*33*3*600**3<B("2e11"))
    check(8*33*6*5500**3/60**3<B("2e9"))
    strong=h*(6*10**7*500+nu*(107*B("2e11")+851*B("2e9")+6*10**7*B("2e8")))
    line=nu*100*100*(8*h).sqrt()
    print("centre",float(strong),float(line))
    check(strong+line+128*X**B("-.75")<B(".002"))
    check(B(".00932")+B(".008")+B(".002")<nu)
    # first harmonic and fixed-parameter rows
    check(nu*8*600**3*45*h+B("1e-12")<B("2e-9"))
    check(B("2.72e-7")+B("2e-9")+B("1e-10")+B(".4")*B("4e-7")<B("5e-7"))
    check(2*B(".012")*s+s**2+2*B("4.1")*2*h<B("1e-10"))
    check(2*(B(".012")*10000*s+25*s)+B("1e-10")<B(".000002"))
    check(B(".981")+B("16.2")*B(".000002")<1)
    err=1000*h*10000+2*(M+O+V+s)*s*10000+2*s*16+2*B(".004")*2*h*10000
    check(err<B("3e-7"))
    check(B(".912")+886*err<1)
    tr=(2*h).sqrt()
    check((B(".75")).exp()*B(".75")*B(".00475")*16+18*tr*10000<B(".121"))
    print("dimension bound",66*(n+4)*(2*n+5))


if __name__=="__main__":
    check_bounds()
