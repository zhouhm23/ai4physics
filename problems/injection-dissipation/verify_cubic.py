"""Problem 4: rigorous dissipation bound with a cubic background layer.
Run without -O. Requires python-flint."""
from fractions import Fraction as Q
from math import isqrt
from flint import arb, ctx
import time

if not __debug__:
    raise RuntimeError("run without -O")
ctx.prec = 96

S = 10**9
M = 500       # t grid
N = 800       # s grid
P = 4000      # ts grid

start = time.time()
TMAX = 9
table = [0] * (TMAX*P + 1)
for l in range(1, TMAX*P+1):
    a = arb(l) / P
    x = 2*a
    e = (-x).exp()
    u = (1-e)*(1-(1+x+x*x/2)*e)/(8*a**2)
    # upper bound for rho(a)
    val = (u.sqrt()*S).upper()
    table[l] = int(val.ceil().unique_fmpz()) + 1

def ceil_div(a,b):
    return -((-a)//b)

# C(t) = integral_0^1 9 s (1-s)^2 rho(t s) ds.
# Antiderivative of 9 s (1-s)^2 is 9(s^2/2 - 2s^3/3 + s^4/4).
# Use exact primitive with denominator 12*N^4, then multiply.
weights=[]
D=12*N**4
def prim(i):
    # 12*N^4 * 9*(s^2/2 - 2s^3/3+s^4/4), s=i/N
    return 54*i*i*N*N - 72*i**3*N + 27*i**4
for i in range(N):
    wt=prim(i+1)-prim(i)
    assert wt>0
    weights.append(wt)
assert Q(sum(weights),D)==Q(3,4)

def bound(j):
    total=0
    for i in range(N):
        l=j*i*P//(M*N)
        b=(j+1)*(i+1)
        # upper bound of rho <= 0.578 * t*s
        u=ceil_div(578*S*b,1000*M*N)
        if l:
            dd=M*N*l
            u=min(u,ceil_div(table[l]*P*b,dd))
        total += weights[i]*u
    return Q(total,D*S)

def polynomial_add(*ps):
    out=[Q(0)]*max(map(len,ps))
    for p in ps:
        for i,c in enumerate(p):
            out[i]+=c
    return out

def main():
    # Polynomial integrals in s for the lower cubic layer, divided by delta
    # or multiplied appropriately.
    # phi = (1-s)^3 / 2; delta*phi'(r) = -3(1-s)^2/2.
    phi=[Q(1,2),Q(-3,2),Q(3,2),Q(-1,2)]
    dphi=[Q(-3,2),Q(3),Q(-3,2)]

    def square_integral(p):
        return sum(a*b/Q(i+j+1) for i,a in enumerate(p) for j,b in enumerate(p))

    dissip=2*square_integral(dphi)
    mass=2*square_integral(phi)
    # Lower layer: integral of phi * d(phi)/ds. The upper layer has the opposite sign.
    cross=sum(a*b/Q(i+j+1) for i,a in enumerate(phi) for j,b in enumerate(dphi))
    assert dissip==Q(9,10) and mass==Q(1,14)
    assert cross==Q(-1,8)
    assert cross + (-cross)==0

    # Linear small-t estimate and inverse large-t estimate.
    small= sum(Q(9)*c/Q(i+1) for i,c in enumerate([0,0,1,-2,1]))
    large= sum(Q(9)*c/Q(i+1) for i,c in enumerate([1,-2,1]))
    assert small==Q(3,10) and large==3
    # Per wall: delta * integral (3/2)(1-s)^2 * (s/2) rho(ts) ds
    # = delta/12 * C(t), C(t)=integral 9*s*(1-s)^2*rho(ts) ds.
    assert Q(3,4)/9==Q(1,12)
    assert Q(578,1000)**2 > Q(1,3)

    blocks={}
    for j in range(M//4,TMAX*M):
        blocks[j]=bound(j)
        if j%1000==0:
            print("verified t up to",float(Q(j+1,M)),flush=True)

    Cmax=Q(1256,10000)
    middle=max(blocks.values())
    assert middle < Cmax
    assert (large/TMAX)**2 / 8 < Cmax**2

    d=Q(111,2)
    cutoff=Q(91)
    delta=d/10000
    assert 0 < delta < Q(1,2)
    tcut=cutoff*delta

    # Low wave numbers use both walls over the full channel.
    low_last=(tcut*M).__ceil__()
    low=max([Q(1,4)*small/Q(1732,1000)] +
            [v for j,v in blocks.items() if j<low_last])
    assert Q(1732,1000)**2 < 3

    lam=Q(509,200)
    cprod=1-1/lam
    beta=cprod*12/d

    assert 2*low < beta
    high=Cmax*(1+4/(cutoff*(1-2*delta)))
    assert high < beta

    A=dissip/d*(1+(lam-2)**2/(4*(lam-1)))
    B=lam**2*d*mass/(4*(lam-1))

    x=Q(22,7*90)
    assert x/(1-x*x/2)<Q(35,1000)
    eps=A+B*Q(35,1000)**2
    old=Q(69169,4058700)+Q(5741027,1304000)*Q(35,1000)**2
    assert eps < Q(2209,100000)

    # The new quadratic polynomial is smaller for every real q.
    assert A < Q(69169,4058700)
    assert B < Q(5741027,1304000)

    print("middle maximum enclosure", middle, float(middle))
    print("low wave-number enclosure",float(2*low))
    print("high wave-number enclosure",float(high))
    print("allowed beta",float(beta))
    print("A =",A,float(A))
    print("B =",B,float(B))
    print("epsilon <=",eps,float(eps),"< 0.02209")
    print("previous bound at q=0.035:",float(old))
    print("relative reduction:",float(1-eps/old))
    print("seconds",round(time.time()-start,2))

if __name__=="__main__":
    main()
