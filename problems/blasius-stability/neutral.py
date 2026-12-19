"""Bivariate Evans-function enclosure. Uses the profile and constants of verify."""
import verify as v
from verify import C,R,P,Q,Path,profile,conv,check,norm,M,N,T,a
R0=R('426.5847994545645')
c=C('.39663731595142061')
d=R('2e-12')
r=R('5e-16')
iK=C(0,a*R0/R(2).sqrt())
v.iK,v.c=iK,c
b=d/R0
J=4
indices=[(i,n-i) for n in range(J+1) for i in range(n+1)]
zero=[Q()]*6

def block(start,G,H):
    g,h=G.coeffs(),H.coeffs()
    g+=[C(0)]*(N-len(g))
    h+=[C(0)]*(N-len(h))
    pol={}
    residual=size=R(0)
    for n0 in range(J+3):
        for i in range(n0+1):
            j=n0-i
            x=pol.get((i-1,j),zero)
            y=pol.get((i,j-1),zero)
            z=pol.get((i-1,j-1),zero)
            def dg(k):
                return b*(G-a*a)*y[k]-iK*r*(x[k]+b*z[k])
            s1=dg(1)
            s2=dg(3)-b*H*y[0]
            s3=-b*H*y[1]
            if n0>J:
                residual+=norm(s1)+norm(s2)+norm(s3)
                continue
            A,B,L,D,E,F=([w] for w in start[i,j])
            for n in range(N):
                rhs=(B[n],L[n]+D[n],E[n]+conv(g,B,n)+s1[n],E[n]+a*a*B[n],
                     F[n]+a*a*L[n]+conv(g,D,n)-conv(h,A,n)+s2[n],-conv(h,B,n)+s3[n])
                for w,u in zip((A,B,L,D,E,F),rhs):
                    w.append(((u-4*w[n])/(M*(n+1))).mid())
            polys=pol[i,j]=tuple(map(Q,(A,B,L,D,E,F)))
            A,B,L,D,E,F=polys
            rhs=B,L+D,E+G*B+s1,E+a*a*B,F+a*a*L+G*D-H*A+s2,-H*B+s3
            residual+=sum(norm(M*w.derivative()+4*w-u) for w,u in zip(polys,rhs))
            size+=sum(norm(w) for w in polys)
    return {ij:[p(1) for p in pol[ij]] for ij in indices},residual.upper(),size.upper()

def solve():
    digits=''.join(Path('../blasius-wall-shear/digits.txt').read_text().split())
    s=R('0.'+digits)
    state=[R(0),R(0),s.mid()]
    err=R('1e-99')
    check(abs(s-state[2])+R('1e-1024')<err)
    Y={ij:[C(0)]*6 for ij in indices}
    Y[0,0][5]=C(1)
    e=R(0)
    for n in range(T*M):
        state,err,G,H=profile(state,err)
        Y,res,size=block(Y,G,H)
        e=((e+(res+1000*err*size)/M)*(R(4)/M).exp()).upper()
    print('error',e)
    check(e<R("1e-26") and err<R("1e-80"))
    check(state[0]-err>20 and state[2]+err<R("6e-46"))
    check(sum(abs(x) for y in Y.values() for x in y)<R(".001"))
    scale=(T-state[0])/R(2).sqrt()
    print('Rdelta center',scale*R0)
    check((scale+R('1e-45'))*(R0+d)<R('519.060117451779'))
    check((scale-R('1e-45'))*(R0-d)>R('519.060117451773'))
    l=(a*a+iK*(1-c)).sqrt()
    p={(i,n-i):C(0) for n in range(J+2) for i in range(n+1)}
    for (i,j),(A,B,L,D,E,F) in Y.items():
        p[i,j]+=a*L+a*l*B+E+l*D+F/(a+l)
        t=(a*B+D-F/(a+l)**2)*iK/(2*l)
        p[i+1,j]-=r*t
        p[i,j+1]+=b*(1-c)*t
    A=p.pop((1,0))
    alpha=-p.pop((0,1))/A
    beta=-p.pop((0,0))/A
    high=sum(abs(q) for q in p.values())
    print('linear',abs(A),'slope',alpha,'offset',beta,'higher',high)
    check(abs(A)>R('1e-16') and high<R('1e-25'))
    check(abs(alpha)<R('.6') and alpha.imag>R('.2') and abs(beta)<R('.06'))
    print('Verified transverse crossing')
if __name__=='__main__':
    solve()
