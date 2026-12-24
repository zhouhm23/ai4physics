"""Local weak equations for the archived cylinder field, radius units."""
from math import comb
from flint import acb, arb_mat
from band_exterior import B, check, herm, jets, trans

order = 32
rule = [B.legendre_p_root(order, j, weight=True) for j in range(order)]
nodes = [(z+1)/2 for z, _ in rule]
weights = [w/2 for _, w in rule]


def bern(z, n):
    return [comb(n, i)*z**i*(1-z)**(n-i) for i in range(n+1)]


P = arb_mat([bern(z, 5) for z in nodes])
D = arb_mat([[5*(a-b) for a,b in zip([B(0)]+row, row+[B(0)])]
             for row in (bern(z, 4) for z in nodes)])


def bump(z, width):
    # 64 z^3 (1-z)^3
    y = z*(1-z)
    u = 1-2*z
    return (64*y**3, 192*y*y*u/width, 384*y*(u*u-y)/width**2,
            384*(u**3-6*y*u)/width**3)


def modes(v):
    return [acb(v[0])] + [acb(a,b) for a,b in zip(v[1::2],v[2::2])]


def cells(x,t,data,lo,hi,end):
    L = x[80]-x[53]
    check(L>1 and x[lo]>B('2.55') and x[hi]<B('3.28'))
    check(x[hi]-x[lo]>B('.5') and B('.23')<t[end]<B('.33'))
    check(t[0]==0 and x[53]>2 and x[80]>x[hi])
    if lo==59:
        check(x[lo]>B("2.64"))
    for i in range(lo,hi):
        dx = x[i+1]-x[i]
        check(B('.01')<dx<B('.045'))
        for j in range(end):
            dt = t[j+1]-t[j]
            check(B('.01')<dt<B('.025'))
            check(10*dt<t[end] and 10*dx<x[hi]-x[lo])
            pp,qq = [],[]
            for y in data:
                raw = [[B(float(y[k%3,l%3,i+k//3,j+l//3])) for l in range(6)]
                       for k in range(6)]
                rows = trans([herm(row,dx) for row in trans([herm(row,dt) for row in raw])])
                A = arb_mat(rows)
                check(all(abs(v)<100 for v in A.entries()))
                pp.append((A*P.transpose()))
                qq.append((P*A*D.transpose()/dt).entries())
            angles = [t[j]+dt*z for z in nodes]
            trig = [(a.sin(),a.cos(),bump(a/t[end],t[end])) for a in angles]
            factors = []
            for z in nodes:
                X = x[i]+dx*z
                r = X.exp()
                h = (X-x[53])/L
                chi = 1-h**3*(10-15*h+6*h*h)
                cp = -30*h*h*(1-h)**2/L
                factors.append((r,chi,cp,bump((X-x[lo])/(x[hi]-x[lo]),x[hi]-x[lo])))
            radial = arb_mat([[(chi*D[k,l]/dx+cp*P[k,l])/r for l in range(6)]
                              for k,(r,chi,cp,_) in enumerate(factors)])
            pp = [(radial*A).entries() for A in pp]
            yield (x[i+1].exp()**2-x[i].exp()**2)*dt/2,dx*dt,factors,trig,zip(*pp),zip(*qq)


def compute(lo,hi,end):
    x,t,data = jets('orbit80.npz')
    F0, F1, M = B(0), acb(0), acb(0)
    size,grad,lap = B(0), B(0), B(0)
    dual = B(0)
    count = 0
    linear = B(0)
    for cell,area,fac,trig,pp,qq in cells(x,t,data,lo,hi,end):
        count += 1
        local = B(0)
        for wx,(r,chi,cp,(a,b,c,d)) in zip(weights,fac):
            for wt,(sine,cosine,(e,f,g,h)) in zip(weights,trig):
                w = wx*wt*area
                p = modes(next(pp))
                q = [v*(chi/r) for v in modes(next(qq))]
                p[0] += (1-chi-cp)*sine
                q[0] += (1-chi)*cosine
                u,v = c*f+a*h,(d-2*c)*e+(b-2*a)*g
                l,k = (b-a)*f,a*g+(2*b-c)*e
                size += w*((a*f)**2+(b*e)**2)
                grad += w/r**2*(2*l*l+(a*g+b*e)**2+((b-c)*e)**2)
                lap += w/r**4*(u*u+v*v)
                M += w*r*(q[1]*a*f+p[1]*b*e)
                def pair(y,z):
                    return (y[0]*z[0]).real+2*sum((a*b.conjugate()).real
                                                   for a,b in zip(y[1:],z[1:]))
                def first(y,z):
                    return sum(y[j+1]*z[j].conjugate()+z[j+1]*y[j].conjugate()
                               for j in range(8))
                # Subtract the gradient of V dot e1 in the linear term.
                j12,j21 = a*g+b*e,(b-c)*e
                rr = 2*l*q[0].real-k*p[0].real+u/(50*r)-l*cosine+j21*sine
                tt = k*q[0].real+2*l*p[0].real-v/(50*r)-j12*cosine-l*sine
                osc = 2*sum(abs(z)**2 for z in p[1:]+q[1:])
                local += w/r**2*(rr*rr+tt*tt+(4*l*l+k*k)*osc)
                F0 -= w*((pair(q,q)-pair(p,p))*l-pair(q,p)*k+(q[0].real*u+p[0].real*v)/(50*r))
                F1 -= w*((first(q,q)-first(p,p))*l-first(q,p)*k+(q[1]*u+p[1]*v)/(50*r))
        dual += local
        linear += (cell*(local+B("1e-11"))).sqrt()
    check(count==(hi-lo)*end)
    err = B(0,'1e-9')
    check(5*B(10)**51*B(10)**(-2*order)<B('1e-11'))
    area = (x[hi].exp()**2-x[lo].exp()**2)*t[end]/2
    return (area.sqrt(), (size+err).sqrt(), (grad+err).sqrt(), (lap+err).sqrt(),
            (dual+err).sqrt(), F0+err, F1+acb(err,err), M+acb(err,err), linear)


def certify():
    root, size, grad, lap, dual, F0, F, M, _ = compute(59,71,14)
    print("sqrt(area), test, gradient, Laplacian, dual",root,size,grad,lap,dual)
    print("mean, first, moment",F0,F,M)
    check(root<B("6.722") and size/B(2).sqrt()<B("1.569"))
    check(dual<B("1.274") and F0>B(".06597"))
    check(B(".406")<abs(M)<B(".407") and abs(F)<B(".241"))
    check((F*M.conjugate()).real < -B(".02198"))
    check(B("2.64").exp()>13 and B(180**2+356**2).sqrt()<3*13**2)
    def df(d):
        return B("1.274")*d+3*d*d
    d=B(".046")
    check(df(d)<F0 and root*B(".0068")<d)
    d=B(".022")
    dm=B("1.569")*d
    check(df(d)*(B(".407")+dm)+B(".241")*dm<B(".02198"))
    check(root*B(".00327")<d)
    check(root*B(".0002500003")+B(".00006")<d)
    print("Certified local RMS floors: mean > .0068, first > .00327")
    root, _, grad, _, _, F0, _, _, linear = compute(57,73,18)
    print("wide patch: mean, linear, quadratic",F0,linear,root*grad)
    check(F0>B(".09497") and linear<B("7.458") and root*grad<B("22.4"))
    d=B(".0122")
    check(B("2.55").exp()>12 and B(180**2+356**2).sqrt()<3*12**2)
    check(linear*d+root*grad*d*d+3*B(".00016")**2<F0)
    check(1/B(92)+B("3e-10")<d and 1/B(23*562)<B("8e-5"))
    # Larger conditional ball for the eliminated variables.
    E,Q,D,Y=map(B,("1e-5","4e-8",".018","3e-10"))
    check(23*(Q+2*(Y+D)*E+281*E**2)<E)
    check(23*(4*Y+2*D+562*E)<B(".958"))
    print("Alternative conditional contraction < .958")


if __name__=='__main__':
    certify()
