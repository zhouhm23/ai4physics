"""Projected momentum coefficients for the archived exterior field."""
from flint import arb as R, acb as Z, arb_mat, ctx
from joint import bern, bump, modes
from band_exterior import check, jets, trans, herm

ctx.prec=160
order=18
rule=[R.legendre_p_root(order,j,weight=True) for j in range(order)]
nodes=[(x+1)/2 for x,_ in rule]
weights=[w/2 for _,w in rule]
P=arb_mat([bern(z,5) for z in nodes])
D=arb_mat([[5*(a-b) for a,b in zip([R(0)]+v,v+[R(0)])]
           for v in (bern(z,4) for z in nodes)])

def samples(x,t,data,i,j):
    dx,dt=x[i+1]-x[i],t[j+1]-t[j]
    check(R('.01')<dx<R('.045') and R('.01')<dt<R('.08'))
    p,q=[],[]
    for y in data:
        raw=[[R(float(y[k%3,l%3,i+k//3,j+l//3])) for l in range(6)]
             for k in range(6)]
        A=arb_mat(trans([herm(row,dx) for row in trans([herm(row,dt) for row in raw])]))
        check(all(abs(v)<100 for v in A.entries()))
        p.append((D*A*P.transpose()/dx).entries())
        q.append((P*A*D.transpose()/dt).entries())
    return dx,dt,zip(*p),zip(*q)

def at(a,n):
    return a[n] if n>=0 else a[-n].conjugate()

from flint import acb_poly
from itertools import product

blocks=[(24,36,14),(59,71,14),(57,73,18)]

def coefficients(x,t,data,feedback=None):
    out={}
    def add(key,value):
        out[key]=out.get(key,0)+value
    for i,j in product(range(73),range(18)):
        active=[a for a,(lo,hi,end) in enumerate(blocks) if lo<=i<hi and j<end]
        if not active: continue
        dx,dt,pp,qq=samples(x,t,data,i,j)
        tests={}
        for a in active:
            lo,hi,end=blocks[a]
            X=x[hi]-x[lo]
            T=t[end]
            check(X>R('.5') and T>R('.23') and X*T<1)
            check(x[lo].exp()>[R('2.9'),R(14),R('12.8')][a])
            tests[a]=([bump((x[i]-x[lo]+dx*z)/X,X) for z in nodes],
                      [bump((t[j]+dt*z)/T,T) for z in nodes])
        for ix,wx in enumerate(weights):
            inv=(-(x[i]+dx*nodes[ix])*2).exp()
            for it,wt in enumerate(weights):
                w=wx*wt*dx*dt
                p=modes(next(pp))
                q=modes(next(qq))
                Pn=acb_poly([at(p,m) for m in range(-8,9)])
                Qn=acb_poly([at(q,m) for m in range(-8,9)])
                diag=Qn*Qn-Pn*Pn
                mix=Pn*Qn
                V={}
                for s in active:
                    a,b,c,d=tests[s][0][ix]
                    e,f,g,h=tests[s][1][it]
                    V[s]=(a*f,b*e,(b-a)*f,a*g+(2*b-c)*e,c*f+a*h,(d-2*c)*e+(b-2*a)*g)
                for s,(A,C,l,k,u,v) in V.items():
                    if feedback is not None:
                        def plus(key,y):
                            feedback[key]=feedback.get(key,R(0))+y
                        plus((s,0),-w*inv*(A*u+C*v))
                        for n in range(1,9):
                            plus((s,n),w*inv**2*(4*l*l+k*k)*(abs(q[n])**2+abs(p[n])**2))
                    for n in range(17):
                        add(('F',s,n),-w*inv*(diag[n+16]*l-mix[n+16]*k))
                    for n in range(9):
                        add(('M',s,n),w*(q[n]*A+p[n]*C))
                        add(('F',s,n),-w*inv*(q[n]*u+p[n]*v)/50)
                    for b,(B,D,*_) in V.items():
                        add(('S',s,b),w*(A*B+C*D))
                        L=-w*inv*(2*B*l-D*k)
                        J=w*inv*(2*D*l+B*k)
                        add(('H',s,b,0),-w*inv*(B*u+D*v)/50)
                        for n in range(9):
                            add(('H',s,b,n),L*q[n]+J*p[n])
                        for c,(E,G,*_) in V.items():
                            add(('T',s,b,c),(L*E+J*G)/2)
    err=R(0,'1e-14')
    check(2*R(10)**21*R('.045')**18/R.fac_ui(18)<R('1e-14'))
    for key,z in out.items():
        if key[0] in ('T','S'):
            out[key]=Z(z+err)
        else:
            out[key]=z+Z(err,err)
    return out
