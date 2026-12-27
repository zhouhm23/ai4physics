"""Local obstruction at the old downstream switch."""
from wide_data import B,check

x=B(10)
y=B(190)
nu=B(".02")
a,b,c,d=B(2048)/3003,B(1024)/385,B(1024)/35,B(4608)/7
V=(x*y*(a*b/x**2+a*b/y**2)).sqrt()
D=(x*y*(a*c/x**4+2*b*b/(x*y)**2+a*c/y**4)).sqrt()
L=(x*y*(a*d/x**6+3*b*c/(x**4*y**2)+3*b*c/(x**2*y**4)+a*d/y**6)).sqrt()
print("test",V,D,L)
check(V<6 and D<2 and L<1)
A=B("1.315")**2/(4*(2*B.pi()*nu).sqrt())
check(A>B("1.21"))
s=[B(".046"),B(".000048"),B("1.5e-7"),B("8e-10"),B("6e-12")]
h=[B(1),B(".094"),B(".015"),B(".0075"),B(".00225")]
from math import comb
def diff(n):
    return sum(comb(n,i)*s[i]*h[n-i] for i in range(n+1))
err=B(".0005")*h[3]+diff(3)-s[0]*h[3]+B(".0005")*diff(3)+nu*diff(4)
res=B(".8")*A*x*y*(B(32)/35)**2*(B(".0452")/400-err)
print("gap",res)
check(res>B(".16"))
check(B("2.1")*B(".07")+B(".061")*B(".07")**2<B(".16"))
check(B("1.01")*D+B(".01")*V+nu*L<B("2.1"))
