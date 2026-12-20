"""Bound a reconstructed field's speed, strain and spin, NOT the exact steady branch."""
from steady import fd
import numpy as np
from flint import arb,ctx
from math import pi
import sys
ctx.prec=144

def jets(x,t,psi):
    # The resulting binary64 jets, not exact derivatives, DEFINE the interpolant.
    xx=[np.eye(len(x))]+[fd(len(x)-1,x[-1],i)[1] for i in (1,2)]
    tt=[np.eye(len(t))]+[fd(len(t)-1,pi,i,.68,-1)[1] for i in (1,2)]
    data=np.array([[(T@(X@psi).T).T for T in tt] for X in xx])
    data[:2,:,0,:]=0
    data[:,::2,:,[0,-1]]=0
    return data

def herm(v,h):
    a,b,c,d,e,f=v
    return [a,a+h*b/5,a+2*h*b/5+h*h*c/20,d-2*h*e/5+h*h*f/20,d-h*e/5,d]

def deriv(a,h):
    return [[(y-x)*(len(r)-1)/h for x,y in zip(r,r[1:])] for r in a]

def trans(a):
    return list(zip(*a))

def hull(a):
    # outward hull of the Bernstein coefficients
    v=a[0][0]
    for row in a:
        for x in row:
            v=v.union(x)
    return v

def ceil_milli(x):
    return int((1000*x).upper().ceil().unique_fmpz())

def bound(x,t,data,Re,omega,visit=None):
    assert np.all(np.isfinite(data))
    assert np.all(data[:2,:,0,:]==0) and np.all(data[:,::2,:,[0,-1]]==0)
    x=list(map(arb,x))
    t=list(map(arb,t[:-1]))+[arb.pi()]
    assert x[0]==t[0]==0
    assert all(a<b for v in [x,t] for a,b in zip(v,v[1:]))
    start=len(x)*2//3
    length=x[-1]-x[start]
    y=np.vectorize(lambda z: arb(float(z)),otypes=[object])(data)
    envelope=[1000,0,0]
    taus=[arb(k)/100 for k in range(16,77,4)]
    cutoff=[ceil_milli(tau*Re/4) for tau in taus]
    for i in range(len(x)-1):
        dx=x[i+1]-x[i]
        xi=x[i].union(x[i+1])
        r=xi.exp()/2
        if i>=start:
            z=(xi-x[start])/length
            # monotone transition for the value
            f=lambda z: 1-z**3*(10-15*z+6*z*z)
            chi=f((x[i]-x[start])/length).union(f((x[i+1]-x[start])/length))
            cp=-30*z*z*(1-z)**2/length
            cpp=-60*z*(1-z)*(1-2*z)/length**2
        for j in range(len(t)-1):
            dt=t[j+1]-t[j]
            jet=[[y[l%3,m%3,i+l//3,j+m//3] for m in range(6)] for l in range(6)]
            a=trans([herm(row,dx) for row in trans([herm(row,dt) for row in jet])])
            ax=trans(deriv(trans(a),dx))
            at=deriv(a,dt)
            p,q=hull(ax),hull(at)
            pp,pq,qq=hull(deriv(trans(ax),dx)),hull(deriv(ax,dt)),hull(deriv(at,dt))
            if i>=start:
                angle=t[j].union(t[j+1])
                b,d=r*angle.sin(),r*angle.cos()
                dif=hull(a)-b
                pp=b+chi*(pp-b)+2*cp*(p-b)+cpp*dif
                pq=d+chi*(pq-d)+cp*(q-d)
                qq=-b+chi*(qq+b)
                p=b+chi*(p-b)+cp*dif
                q=d+chi*(q-d)
            speed=(abs(p).upper()**2+abs(q).upper()**2).sqrt()/r.lower()
            strain=(abs(pq-q).upper()**2+abs((qq-pp)/2+p).upper()**2).sqrt()/r.lower()**2
            spin=abs(pp+qq).upper()/(2*r.lower()**2)
            if visit is not None:
                visit(i,j,speed.upper(),strain.upper(),spin.upper())
            envelope=[max(a,ceil_milli(b)) for a,b in zip(envelope,[speed,strain,spin])]
            for l,tau in enumerate(taus):
                cutoff[l]=max(cutoff[l],ceil_milli(tau*Re*speed**2/4+((strain/tau)**2+spin**2).sqrt()))
    print("transition node",start,"speed, strain, spin (milli)",envelope)
    print("tau",16+4*cutoff.index(min(cutoff)),"/100; H (milli)",min(cutoff),
          "last k",min(cutoff)//omega)

if __name__=="__main__":
    with np.load(sys.argv[1]) as f:
        x,t,psi=f['x'],f['t'],f['psi']
    data=jets(x,t,psi)
    bound(x,t,data,48,720)
