"""Exact rational upper-bound certificate for pipe energy Reynolds number.
Python standard library only. Run without -O."""
import json
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError("run without -O")

class C:
    def __init__(self, re=0, im=0):
        if isinstance(re, C):
            self.re, self.im = re.re, re.im
        else:
            self.re, self.im = Q(re), Q(im)
    def __add__(self, o):
        o=C(o); return C(self.re+o.re, self.im+o.im)
    __radd__=__add__
    def __neg__(self): return C(-self.re,-self.im)
    def __sub__(self,o): return self+-C(o)
    def __mul__(self,o):
        o=C(o)
        return C(self.re*o.re-self.im*o.im, self.re*o.im+self.im*o.re)
    __rmul__=__mul__
    def conj(self): return C(self.re,-self.im)
    def __eq__(self,o):
        o=C(o); return self.re==o.re and self.im==o.im
    def __repr__(self): return f"({self.re}+{self.im}i)"

def add(a,b):
    return [(a[i] if i<len(a) else C())+(b[i] if i<len(b) else C())
            for i in range(max(len(a),len(b)))]
def scale(a,c): return [x*c for x in a]
def deriv(a): return [j*a[j] for j in range(1,len(a))] or [C()]
def divr(a):
    if a and not a[0]==0: raise AssertionError("singular at axis")
    return a[1:] or [C()]

def inner(a,b):
    total=Q(0)
    for i,x in enumerate(a):
        if x==0: continue
        for j,y in enumerate(b):
            if y==0: continue
            total += (x.conj()*y).re / (i+j+2)
    return total

def main():
    data=json.loads(Path(__file__).with_name("trial.json").read_text())
    n=data["n"]; k=Q(data["k"])
    assert n==1 and k!=0
    A=[C(Q(a),Q(b)) for a,b in data["A"]]
    B=[C(Q(a),Q(b)) for a,b in data["B"]]
    # A=ux+i uy without the factor exp(i(n+1)theta+ikz).
    # B=ux-i uy without the factor exp(i(n-1)theta+ikz).
    D=add(scale(add(deriv(A),deriv(B)),C(Q(1,2))),divr(A))
    W=scale(D,C(0,1/k))  # ik W = -D

    # Cartesian smoothness at the axis and exact no-slip boundary conditions.
    for f,m in [(A,n+1),(B,n-1),(W,n)]:
        for j,x in enumerate(f):
            if x!=0:
                assert j>=abs(m) and (j-abs(m))%2==0
        assert sum(f,C())==0

    ur=scale(add(A,B),C(Q(1,2)))
    ut=scale(add(A,scale(B,-1)),C(0,Q(-1,2)))
    # Multiply the continuity equation by r so every term is a polynomial.
    rmul=lambda f: [C()]+list(f)
    div=add(rmul(deriv(ur)),add(ur,add(scale(ut,C(0,n)),rmul(scale(W,C(0,k))))))
    assert all(x==0 for x in div), "nonzero divergence"

    # Cartesian components avoid singular derivative terms.
    E=Q(0)
    for f,m,weight in [(A,n+1,Q(1,2)),(B,n-1,Q(1,2)),(W,n,Q(1))]:
        df=deriv(f)
        ang=scale(divr(f),C(0,m)) if m else [C()]
        E += weight*(inner(df,df)+inner(ang,ang)+k*k*inner(f,f))

    # Check dissipation against the cylindrical formula as well.
    Ecyl=Q(0)
    for df in [deriv(ur),deriv(ut),deriv(W)]:
        Ecyl += inner(df,df)
    for f,m in [(ur,n),(ut,n),(W,n)]:
        Ecyl += k*k*inner(f,f)
    gr=divr(add(scale(ur,C(0,n)),scale(ut,-1)))
    gt=divr(add(scale(ut,C(0,n)),ur))
    gz=scale(divr(W),C(0,n))
    for f in [gr,gt,gz]:
        Ecyl += inner(f,f)
    assert E==Ecyl

    # Complex production form 2 Re integral r conj(ur) W r dr.
    shifted=[C()]+W
    P=2*inner(ur,shifted)
    assert E>0 and P!=0
    quotient=E/abs(P)
    assert quotient < Q(8152,100)
    print("smooth at axis: yes")
    print("zero at wall: exact")
    print("divergence: exactly zero")
    print("Cartesian and cylindrical dissipation: exactly equal")
    # Print decimal enclosure.
    den=10**10
    scaled=quotient*den
    lo=scaled.numerator//scaled.denominator
    hi=lo if scaled==lo else lo+1
    print(f"{lo}/{den} <= quotient <= {hi}/{den}")
    print(f"decimal bounds: {lo//den}.{lo%den:010d}, {hi//den}.{hi%den:010d}")
    print("certified: energy Reynolds number < 81.52")

if __name__=="__main__":
    main()
