from flint import ctx, arb as R, acb as C, arb_poly as P, acb_poly as Q
from pathlib import Path
ctx.prec=340
M,N,J,T=4,105,5,22
a=R('.249651365')/R(2).sqrt()
Re=R('426.584800')/R(2).sqrt()
iK=C(0,a*Re)
c=C('.39663731588431','.00000000002966')
r=R('1e-11')
g1=-iK*r
def norm(p):
    return sum((abs(x).upper() for x in p.coeffs()),R(0)).upper()
def conv(x,y,n):
    return sum((x[k]*y[n-k] for k in range(n+1)),C(0))
def check(ok,*data):
    if not ok: raise ArithmeticError(*data)
def profile(start,err):
    f,u,s=([v] for v in start)
    for n in range(N):
        d=M*(n+1)
        f.append((u[n]/d).mid())
        u.append((s[n]/d).mid())
        s.append((-sum(f[j]*s[n-j] for j in range(n+1))/(2*d)).mid())
    F,U,S=map(P,(f,u,s))
    H=F*S*R(".5")
    res=norm(M*F.derivative()-U)+norm(M*U.derivative()-S)+norm(M*S.derivative()+H)
    err=((M*err+res)/(M-1)).upper()
    check(err<R('1e-60'),err)
    check(norm(S)<1 and norm(F)<23 and norm(H)<R('.17'),norm(H))
    return [p(1) for p in (F,U,S)],err,Q(U)*iK+a*a-iK*c,Q(H)*iK

def block(start,G,H):
    g,h=G.coeffs(),H.coeffs()
    g+= [C(0)]*(N-len(g))
    h+= [C(0)]*(N-len(h))
    result=[]
    residual=R(0)
    size=R(0)
    prev=[Q()]*6
    for j in range(J+1):
        A,B,L,D,E,F=([x] for x in start[j])
        for n in range(N):
            d=M*(n+1)
            rhs=(B[n],L[n]+D[n],E[n]+conv(g,B,n)+g1*prev[1][n],E[n]+a*a*B[n],
                 F[n]+a*a*L[n]+conv(g,D,n)+g1*prev[3][n]-conv(h,A,n),-conv(h,B,n))
            for y,z in zip((A,B,L,D,E,F),rhs):
                y.append(((z-4*y[n])/d).mid())
        polys=tuple(map(Q,(A,B,L,D,E,F)))
        A,B,L,D,E,F=polys
        rhs=B,L+D,E+G*B+g1*prev[1],E+a*a*B,F+a*a*L+G*D+g1*prev[3]-H*A,-H*B
        residual+=sum(norm(M*y.derivative()+4*y-z) for y,z in zip(polys,rhs))
        size+=sum(norm(y) for y in polys)
        result.append([p(1) for p in polys])
        prev=polys
    residual+=abs(g1)*(norm(prev[1])+norm(prev[3]))
    return result,residual.upper(),size.upper()

def solve():
    digits=''.join(Path('../blasius-wall-shear/digits.txt').read_text().split())
    s=R('0.'+digits)
    state=[R(0),R(0),s.mid()]
    err=R('1e-99')
    check(abs(s-state[2])+R('1e-1024')<err)
    Y=[[C(0)]*6 for _ in range(J+1)]
    Y[0][5]=C(1)
    e=R(0)
    for n in range(T*M):
        state,err,G,H=profile(state,err)
        Y,res,size=block(Y,G,H)
        e=((e+(res+1000*err*size)/M)*(R(4)/M).exp()).upper()
        if n%8==7: print((n+1)//M,err.str(3),e.str(3),size.str(3),flush=True)
    check(e<R("1e-27") and err<R("1e-80"))
    check(state[0]-err>20 and state[2]+err<R("6e-46"))
    displacement=T-state[0]+err+R("1e-46")
    check(Re*displacement<R("519.06011812"),Re*displacement)
    print("Upper bound on displacement Reynolds number", (Re*displacement).upper())
    l=(a*a+iK*(1-c)).sqrt()
    dl=g1/(2*l)
    def val(v):
        A,B,L,D,E,F=v
        return a*L+a*l*B+E+l*D+F/(a+l)
    def der(v):
        A,B,L,D,E,F=v
        return dl*(a*B+D-F/(a+l)**2)
    p=Q([val(v) for v in Y])+Q([der(v) for v in Y]).left_shift(1)
    print([abs(x).str(6) for x in p.coeffs()])
    check(sum(abs(x) for y in Y for x in y)<R(".001"))
    check(abs(p[1])>R("2e-12"))
    check(norm(p-Q([0,p[1]]))<R("1e-14"))
    check(c.imag>r)
    print("All finite inequalities passed.")
if __name__ == "__main__":
    solve()
