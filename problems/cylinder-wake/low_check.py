"""Exact first harmonic test for the rounded bilinear surrogate, radius units."""
from fractions import Fraction as Q
from math import comb, factorial, lcm, isqrt
import hashlib
import numpy as np
from low_fit import nodes, SCALE

def check(ok):
    if not ok:
        raise ArithmeticError('certificate failed')

# p(r)=(1-(r/4)^2)^4 on [-4,4], zero outside
def poly(order):
    return {2*i-order: Q((-1)**i*comb(4,i)*factorial(2*i),
                        16**i*factorial(2*i-order))
            for i in range(5) if 2*i >= order}

def integrate(poly):
    return sum(c*2*4**(i+1)/(i+1) for i,c in poly.items() if i%2==0)

def inner(i,j):
    return sum(a*b*2*4**(m+n+1)/(m+n+1)
               for m,a in poly(i).items() for n,b in poly(j).items() if (m+n)%2==0)

def weights(origin,length,count,center,order):
    h=Q(length,count-1)
    rows=[]
    for i in range(count-1):
        x=origin-center+i*h
        lo=max(x,-4)
        hi=min(x+h,4)
        if lo>=hi:
            rows.append([0]*6)
            continue
        a,b,c=[sum(v*(hi**(n+j+1)-lo**(n+j+1))/(n+j+1)
                   for n,v in poly(order).items()) for j in range(3)]
        edge=(b-a*x)/h
        sq=(c-2*x*b+a*x*x)/(h*h)
        rows.append([a-edge,edge,a-2*edge+sq,edge-sq,edge-sq,sq])
    D=lcm(*(v.denominator for row in rows for v in row))
    return D,np.array([[int(D*v) for v in row] for row in rows],dtype=object).T

def moment(data,i,j):
    dx,x=WX[i]
    dy,y=WY[j]
    result=0
    for (ix,iy),array in data.items():
        result+=y[iy]@array@x[ix]
    return Q(int(result),dx*dy)

def upper_root(q):
    return Q(isqrt(q.numerator*10**14//q.denominator)+1,10**7)

def projections(h,part):
    # Every entry is bounded by 10^6 * 2. Convolution sums stay in int64.
    def patch(x,y):
        return h[:,y:y+49,x:x+99]
    v=[{(x,y):patch(x,y)[1,:,:,i,part].astype(object)
        for x in (0,1) for y in (0,1)} for i in (0,1)]
    stress=[{},{}]
    def cross(a,b):
        # real/imag parts of a * conjugate(b)
        return (a[...,part]*b[...,0]+(1-2*part)*a[...,1-part]*b[...,1]).sum(axis=0)
    for x in (0,1):
        for y in (0,1):
            u=patch(x,y)[1:]
            for X in (0,1):
                for Y in (0,1):
                    w=patch(X,Y)[:-1]
                    k=2+2*x+X,2+2*y+Y
                    stress[0][k]=(2*(cross(u[...,0,:],w[...,0,:])-cross(u[...,1,:],w[...,1,:]))).astype(object)
                    stress[1][k]=(cross(u[...,0,:],w[...,1,:])+cross(u[...,1,:],w[...,0,:])).astype(object)
    M=(moment(v[0],0,1)-moment(v[1],1,0))/SCALE
    L=(moment(v[0],2,1)+moment(v[0],0,3)-moment(v[1],3,0)-moment(v[1],1,2))/SCALE
    B=(moment(stress[0],1,1)+moment(stress[1],0,2)-moment(stress[1],2,0))/SCALE**2
    return M,B+L/50

h=nodes()
print("nodes SHA256",hashlib.sha256(h.tobytes()).hexdigest())
check(h.shape==(13,50,100,2,2) and h.max()<=2*SCALE and h.min()>=-2*SCALE)
check((h[0,...,1]==0).all())
rms=upper_root(Q(int(np.sum(h[0]**2+2*(h[1:]**2).sum(axis=0),axis=(-2,-1)).max()),SCALE**2))
phi=upper_root(2*inner(0,0)*inner(1,1))
strain=upper_root(2*inner(2,2)*inner(0,0)+2*inner(0,2)**2)
lap=upper_root(2*(inner(2,2)*inner(1,1)+inner(0,0)*inner(3,3)+2*inner(2,0)*inner(1,3)))
print('rms,phi,strain,lap',*map(float,[rms,phi,strain,lap]))
WX=[weights(2,14,100,7,i) for i in range(4)]
WY=[weights(-4,8,50,0,i) for i in range(4)]
mr,br=projections(h,0)
mi,bi=projections(h,1)
a=mr*mr+mi*mi
w=(mr*bi-mi*br)/a
r=(mr*br+mi*bi)/a
print('mr mi br bi omega residual_ratio',*map(float,[mr,mi,br,bi,w,r]))

check(a>Q('1.7955')**2)
check(Q('.5328633')<w<Q('.5328634'))
check(Q('.0007475')<abs(r)<Q('.0007476'))
check(phi**2<2*Q('1.321')**2)
check(rms*strain+lap/(50*Q('1.4142')) < Q('2.521'))
check(Q('1.4142')**2<2)
check(h.shape[0]==13)
# Weighted window norms. exp(x) <= 1/(1-x) on 0 <= x < 1.
def sup(n):
    return upper_root(Q(int(np.sum(h[n]**2,axis=(-2,-1)).max()), SCALE**2))
W=sup(0)+2*sum(sup(n)*Q(4096,4096-n) for n in range(1,13))
check(W<Q('2.226'))
check(11*(W-sup(0))<12)
check(4*2*sum(sup(n)*Q(1024,1024-n) for n in range(1,13))<5)
print("window bounds W < 2.226, nonzero L2 sum < 12, weighted L4 sum < 5")
def atan(x):
    a=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(10))
    return a,a+x**21/21
al,ah=atan(Q(1,5))
bl,bh=atan(Q(1,239))
pl,ph=16*al-4*bh,16*ah-4*bl
def tube(d):
    m=Q('1.7955')
    c=d*(Q('2.521')+3*d/2)
    b=d*Q('1.321')
    return (m*w-c)/(m+b),(m*w+c)/(m-b)
for d,lo,hi in [('.002','.16846','.17077'),('.007','.16561','.17366')]:
    l,u=tube(Q(d))
    check(l>Q(lo)*ph and u<Q(hi)*pl)
    print('if local error <=',d,'then',lo,'< St <',hi)
d=Q('.00041')
_,u=tube(d)
check(d*(Q('2.521')+Q('1.321')*u+3*d/2)<Q('1.7955')*abs(r))
print('Every exact positive-frequency solution has local error > 0.00041.')

# The n=24 product is exactly h_12 tensor h_12.
# Integrate its squared Frobenius norm by the closed five-node rule.
v=h[12].astype(object)
total=0
for j,wy in enumerate([7,32,12,32,7]):
    row=(4-j)*v[:-1]+j*v[1:]
    for i,wx in enumerate([7,32,12,32,7]):
        val=(4-i)*row[:,:-1]+i*row[:,1:]
        total+=wx*wy*int(np.sum(np.sum(val*val,axis=(-1,-2))**2))
top=Q(112*total,99*49*90**2*(16*SCALE)**4)
print("n=24 squared stress norm",float(top))
check(4*top>Q('1e-12'))
print("window-only two-sided stress sum for cutoff 12..23 exceeds 1e-6")

# Local solenoidality test on whole grid cells contained in the test square.
x,y=Q(14,99),Q(8,49)
du=np.diff(h[...,0,:],axis=2)
dv=np.diff(h[...,1,:],axis=1)

d0=396*(du[:,1:]+du[:,:-1])+343*(dv[:,:,1:]+dv[:,:,:-1])
d1=343*np.diff(dv,axis=2)
d2=396*np.diff(du,axis=1)
def lower(sl):
    D2=Q()
    for z,l,g in [(d0,36,(1/x**2+1/y**2)/90),(d1,180,1/(150*x**2)+1/(630*y**2)),(d2,180,1/(630*x**2)+1/(150*y**2))]:
        a=z[:,:,sl,:].astype(object)
        tot=int((a[0]**2).sum()+2*(a[1:]**2).sum())
        D2+=x*y*tot/((112*SCALE*l)**2*g)
    return D2
print("divergence lower bound (inner,full)",float(lower(slice(8,63)))**.5,float(lower(slice(None)))**.5)

check(lower(slice(8,63))>Q('.001318')**2)
check(lower(slice(None))>Q('.001501')**2)
