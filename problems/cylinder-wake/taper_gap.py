"""Uniform obstruction across a class of transverse taper profiles."""
from math import comb
from wide_data import B,check

x,y=B(10),B("7.5")
nu=B(".02")
a,b,c,d=B(2048)/3003,B(1024)/385,B(1024)/35,B(4608)/7
V=(x*y*(a*b/x**2+a*b/y**2)).sqrt()
D=(x*y*(a*c/x**4+2*b*b/(x*y)**2+a*c/y**4)).sqrt()
L=(x*y*(a*d/x**6+3*b*c/(x**4*y**2)+3*b*c/(x**2*y**4)+a*d/y**6)).sqrt()
print("test",V,D,L)
ck=B("1.315")**2/(4*(2*B.pi()*nu).sqrt())
check(ck>B("1.21"))
s=[B(".046"),B(".000048"),B("1.5e-7"),B("8e-10"),B("6e-12")]
h=[B(1),B(".094"),B(".015"),B(".0075"),B(".00225")]
p=[B(1),B(".027"),B(".0013"),B(".00018"),B(".000016")]
def diff(n):
    return sum(comb(n,i)*s[i]*h[n-i] for i in range(n+1))
u=[diff(i) for i in range(5)]
dx=u[3]+u[1]*p[2]
dy=u[2]*p[1]+u[0]*p[3]
lap=u[4]+2*u[2]*p[2]+u[0]*p[4]
px=B(".0005")+B("2.1")*u[0]*p[1]
py=B(".0005")+B("2.1")*u[1]
err=B(".0005")*h[3]+u[3]-s[0]*h[3]+s[1]*p[2]+px*dx+py*dy+nu*lap
res=B(".8")*ck*x*y*(B(32)/35)**2*(B(".0452")/800-err)
coef=(1+px+py)*D+B(".003")*V+nu*L
print("lower bound",res,"linear",coef)
check(B(".000002")+B("2.1")*(2*u[1]*p[1]+u[2]+u[0]*p[2])<B(".003"))
check(res>B(".0028") and coef<B(".93"))
check((B(6)/x**2)**2+(B(6)/y**2)**2+2*(B(4)/(x*y))**2<B(".15")**2)
check(B(".93")*B(".003")+B(".15")*B(".003")**2<B(".0028"))
