"""Local Blasius neutral-curve enclosure by a weighted Taylor expansion."""
import verify as v
from verify import C,R,Q,conv,check,norm,profile,T,M,N,Path
a=R('.249651365')/R(2).sqrt()
R0=R('426.5847994545645')
K=C(0,a*R0/R(2).sqrt())
c=C('.39663731595142061')
b=R('8e-8')/R('.249651365')
d=R('1e-9')/R0
l=R('.293088407')*R('8e-8')
r=R('5e-13')
v.a,v.iK,v.c=a,K,c
O=(0,0,0)
X,Y,Z=(1,0,0),(0,1,0),(0,0,1)
J=6
def add(*args):
    out={}
    for x in args:
        for t,w in x.items():
            out[t]=out.get(t,0)+w
    return out
def mul(p,q):
    out={}
    for (i,j,k),u in p.items():
        for (s,t,z),w in q.items():
            e=i+s,j+t,k+z
            out[e]=out.get(e,0)+u*w
    return out
def scale(p,x):
    return {t:w*x for t,w in p.items()}
def norm1(p):
    return sum(abs(w) for w in p.values())
am={O:a,X:a*b}
aa=mul(am,am)
fac=mul({O:1,X:b},{O:1,Y:d})
dc=mul(fac,{X:-K*l,Z:-K*r})
def parameters(g,h):
    return add(aa,scale(fac,g-a*a),dc),scale(fac,h)

def block(start,G,H):
    gg,hh=parameters(G,H)
    g,h=G.coeffs(),H.coeffs()
    g+=[C(0)]*(N-len(g))
    h+=[C(0)]*(N-len(h))
    residual=size=R(0)
    forcing={}
    pol={}
    for ijk,row in start.items():
        s1,s2,s3,s4=forcing.pop(ijk,[Q() for _ in range(4)])
        A,B,L,D,E,F=([w] for w in row)
        for n in range(N):
            rhs=(B[n],L[n]+D[n],E[n]+conv(g,B,n)+s1[n],E[n]+a*a*B[n]+s2[n],
                 F[n]+a*a*L[n]+conv(g,D,n)-conv(h,A,n)+s3[n],-conv(h,B,n)+s4[n])
            for w,u in zip((A,B,L,D,E,F),rhs):
                w.append(((u-4*w[n])/(M*(n+1))).mid())
        polys=pol[ijk]=tuple(map(Q,(A,B,L,D,E,F)))
        A,B,L,D,E,F=polys
        rhs=B,L+D,E+G*B+s1,E+a*a*B+s2,F+a*a*L+G*D-H*A+s3,-H*B+s4
        residual+=sum(norm(M*w.derivative()+4*w-u) for w,u in zip(polys,rhs))
        size+=sum(norm(w) for w in polys)
        for t,gt in gg.items():
            if t==O: continue
            e=tuple(i+j for i,j in zip(ijk,t))
            at,ht=aa.get(t,0),hh.get(t,0)
            vec=forcing.setdefault(e,[Q() for _ in range(4)])
            vec[0]+=gt*B
            vec[1]+=at*B
            vec[2]+=at*L+gt*D-ht*A
            vec[3]-=ht*B
    residual+=sum(norm(w) for vec in forcing.values() for w in vec)
    return {ij:[p(1) for p in polys] for ij,polys in pol.items()},residual.upper(),size.upper()

def terminal(state):
    g,_=parameters(a*a+K*(1-c),C(0))
    root=g[O].sqrt()
    delta=scale({t:w for t,w in g.items() if t!=O},1/g[O])
    check(norm1(delta)<R('1e-6'))
    lam=part={O:root}
    for k in range(1,5):
        part=scale(mul(part,delta),(R('.5')+1-k)/k)
        lam=add(lam,part)
    A,B,L,D,E,F=({t:w[i] for t,w in state.items()} for i in range(6))
    return add(F,mul(add(am,lam),add(mul(am,L),E,mul(lam,add(mul(am,B),D)))))

def solve():
    digits=''.join(Path('../blasius-wall-shear/digits.txt').read_text().split())
    p=[R(0),R(0),R('0.'+digits)]
    err=R('1e-90')
    state={(n-2*j-2*k,j,k):[C(0)]*6 for n in range(J+1)
           for j in range(n//2+1) for k in range(n//2-j+1)}
    state[O][5]=C(1)
    e=R(0)
    for n in range(T*M):
        p,err,G,H=profile(p,err)
        state,res,size=block(state,G,H)
        mu=R('1.1')+norm(H)/6
        e=((e+4*(res+1000*err*size)/M)*(mu/M).exp()).upper()
        if n%16==15: print(n+1,e.str(5),flush=True)
    print('error',e)
    check(p[0]-err>20 and p[2]+err<R("6e-46"))
    check(sum(abs(x) for y in state.values() for x in y)<R(".001"))
    D=terminal(state)
    lead=D.pop(Z)
    check(e<R('1e-27') and abs(lead)>R('7e-13'))
    u,w,q,t=(-D.pop(k)/lead for k in (O,X,(2,0,0),Y))
    check(norm1(D)<R('2.2e-5')*abs(lead))
    check(abs(u)<R('.00006') and abs(w)<R('.0002'))
    check(abs(q)<R('.024') and abs(t)<R('.27') and t.imag>R('.108'))
    m=-u.imag/t.imag
    n=-w.imag/t.imag
    h=-q.imag/t.imag
    check(abs(m)<R('.000045') and abs(n)<R('.0012') and R('.188')<h<R('.189'))
    x=-n/(2*h)
    y=m-h*x*x
    print('quadratic vertex',x.str(16),y.str(16))
    check(abs(x+R('.0030923'))<R('1e-7'))
    check(abs(y-R('.000042445'))<R('1e-9'))
    # Convert the bracket for the local minimum to the displacement scale.
    scale=(T-p[0])/R(2).sqrt()
    lo=(scale-R('1e-45'))*(R0+R('1e-9')*R('.00004240'))
    hi=(scale+R('1e-45'))*(R0+R('1e-9')*R('.00004249'))
    check(lo>R('519.0601174517762317') and hi<R('519.0601174517762319'))
    print('Local minimum enclosed',lo.str(26),hi.str(26))

if __name__=='__main__':
    solve()
