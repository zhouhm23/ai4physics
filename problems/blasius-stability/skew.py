"""Global energy exclusion using the integrated skew kernel."""
from fractions import Fraction as Q
from pathlib import Path
from flint import arb as R, arb_poly as P, ctx
ctx.prec=320
N=1024
S=10**21
T=12
def require(ok):
    if not ok:
        raise ArithmeticError('enclosure check failed')
def up(x):
    return int((x*S).upper().ceil().unique_fmpz())
def profile():
    digits=''.join(Path('../blasius-wall-shear/digits.txt').read_text().split())
    state=R(0),R(0),R('0.'+digits)
    err=R('1e-90')
    grid=[]
    def norm(p):
        return sum(abs(c) for c in p.coeffs())
    for i in range(4*T):
        f,u,s=([v] for v in state)
        for k in range(70):
            d=4*(k+1)
            f.append((u[k]/d).mid())
            u.append((s[k]/d).mid())
            s.append((-sum(f[j]*s[k-j] for j in range(k+1))/(2*d)).mid())
        F,U,W=map(P,(f,u,s))
        res=norm(4*F.derivative()-U)+norm(4*U.derivative()-W)+norm(4*W.derivative()+F*W*R('.5'))
        err=((4*err+res)/3).upper()
        require(norm(W)<1 and err<R('1e-48'))
        grid.extend(up(W(R(j)*4/N)+err) for j in range(N//4))
        state=[p(1) for p in (F,U,W)]
    f,u,w=state
    require(w+err<R('1e-11') and f-err>10 and T-f-err>R('1.72078'))
    return grid

def integral(grid,a):
    # q >= exp(-2a/N). All quantities scaled by S.
    q=up((-2*R(a.numerator)/a.denominator/N).exp())
    J=S//10**11
    Jlist=[]
    for w in reversed(grid):
        J=(w+N-1)//N+(q*J+S-1)//S
        Jlist.append(J)
    p=S
    H=total=0
    for i,j in enumerate(reversed(Jlist),1):
        H+=i*i*p
        total+=H*j*j
        p=(p*q+S-1)//S
    return Q(total,S**3*N**4)+Q(1,10**18)
def solve():
    grid=profile()
    delta=Q('1.72078')
    a=Q(75,10000)
    require(a*a*integral(grid,Q(0))*302**2<4)
    print('low wave numbers cleared',a)
    count=0
    largest=Q(0)
    while True:
        val=integral(grid,a)*a*a
        largest=max(largest,val)
        count+=1
        if a>=8: break
        a*=Q(51,50)
    require(largest<Q('0.010523'))
    require(largest*Q(2501,2500)*Q('33.5')**2<4*delta**2)
    require(302**2<64*3*8**3)
    print(count, 'nodes checked. Global lower bound 33.5.')
if __name__=='__main__':
    solve()
