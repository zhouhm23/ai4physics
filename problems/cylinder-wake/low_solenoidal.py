"""Exact first-harmonic compact test for a solenoidal bicubic stream function."""
import hashlib
from math import comb, lcm
import numpy as np
from low_check import h,Q,poly,check,upper_root,phi,strain,lap,pl,ph
from low_cubic import cubic

p,c=cubic(h)
print("bicubic SHA256",hashlib.sha256(p.tobytes()+c.tobytes()).hexdigest())
check(np.max(p)<=10**11 and np.min(p)>=-10**11)
check(np.max(c)<=10**7 and np.min(c)>=-10**7)
# integer Bezier control net of the stream function
R=99*49*9*10**9
D=112*R
z=np.zeros((4,4,13,49,99,2),dtype=np.int64)
for i in range(4):
    for j in range(4):
        x=int(i>1); y=int(j>1)
        sx=(0,1,-1,0)[i]; sy=(0,1,-1,0)[j]
        sl=np.s_[:,y:y+49,x:x+99,:]
        z[i,j]=p[sl]*(99*49*9)-sx*h[:,:,:,1,:][sl]*(14*49*3*1000)+sy*h[:,:,:,0,:][sl]*(8*99*3*1000)+sx*sy*c[sl]*(14*8*1000)
check(abs(z).max()<5*10**15)

def elevated(f,axis):
    g=np.diff(f,axis=axis)
    check(abs(g).max()<10**15)
    return np.stack([i*np.take(g,max(i-1,0),axis)+(3-i)*np.take(g,min(i,2),axis)
                     for i in range(4)],axis=axis)
u=elevated(z,1)*(49*14)
v=-elevated(z,0)*(99*8)
check(abs(u).max()<=2*D and abs(v).max()<=2*D)
# Integer upper bounds on nodal RMS via upward rounding of magnitudes.
m=10**6
scale=D//m
check(D==m*scale)
W=((abs(u)+scale-1)//scale)**2+((abs(v)+scale-1)//scale)**2
rms=upper_root(Q(int((2*W.sum(axis=(2,5))-W[:,:,0].sum(axis=-1)).max()),m**2))
print("control RMS",float(rms))
amps=[upper_root(Q(int(W[:,:,i].sum(axis=-1).max()),m*m)) for i in range(13)]
wiener=amps[0]+2*sum(amps[i]*Q(4096,4096-i) for i in range(1,13))
print("weighted velocity sum",float(wiener))
# Prepare weights integral of (d^order p/dx^order)* B_i^3 B_j^3.
def moments(start,step,count,order):
    rows=[]
    for k in range(count):
        x=start+k*step
        lo=max(Q(0),(-4-x)/step)
        hi=min(Q(1),(4-x)/step)
        if lo>=hi:
            rows.append([0]*7)
            continue
        powers=[sum(v*comb(n,m)*x**(n-m)*step**(m+1)
                    for n,v in poly(order).items() if n>=m) for m in range(9)]
        integrals=[sum(a*(hi**(m+n+1)-lo**(m+n+1))/(m+n+1)
                       for m,a in enumerate(powers)) for n in range(7)]
        rows.append([sum((-1)**l*comb(6-j,l)*integrals[j+l] for l in range(7-j)) for j in range(7)])
    den=lcm(*(v.denominator for row in rows for v in row))
    arr=np.array([[int(v*den) for v in row] for row in rows],dtype=object).T
    return den,arr

WX=[moments(-5,Q(14,99),99,i) for i in range(4)]
WY=[moments(-4,Q(8,49),49,i) for i in range(4)]
# Match Bernstein product powers with their time-1 moments, retain cells meeting support.
def coeff(f):
    a=f[:,:,:,:,7:64,:].astype(object)
    for i in range(4):
        for j in range(4):
            a[i,j]*=comb(3,i)*comb(3,j)
    return a
def stress_data(f,g):
    # Compute both components of the time-1 tensor.
    out=np.zeros((2,2,7,7,49,57),dtype=object)
    for i in range(4):
        for j in range(4):
            for a in range(4):
                for b in range(4):
                    if i+a>6: raise ArithmeticError
                    for part in (0,1):
                        def cross(x,y):
                            return (x[i,j,1:,:,:,part]*y[a,b,:-1,:,:,0]+
                                   (1-2*part)*x[i,j,1:,:,:,1-part]*y[a,b,:-1,:,:,1]).sum(axis=0)
                        out[part,0,i+a,j+b]+=2*(cross(f,f)-cross(g,g))
                        out[part,1,i+a,j+b]+=cross(f,g)+cross(g,f)
    return out

def linear_data(f):
    out=np.zeros((2,7,7,49,57),dtype=object)
    for i in range(4):
        for j in range(4):
            for a in range(4):
                for b in range(4):
                    out[:,i+a,j+b]+=f[i,j,1].transpose(2,0,1)*(comb(3,a)*comb(3,b))
    return out

def moment(F,i,j):
    dx,X=WX[i]
    dy,Y=WY[j]
    result=sum(Y[b]@F[a,b]@X[a,7:64] for a in range(7) for b in range(7))
    return Q(int(result),dx*dy)

f,g=coeff(u),coeff(v)
stress=stress_data(f,g)
U,V=linear_data(f),linear_data(g)
def projection(k):
    M=(moment(U[k],0,1)-moment(V[k],1,0))/D
    L=(moment(U[k],2,1)+moment(U[k],0,3)-moment(V[k],3,0)-moment(V[k],1,2))/D
    B=(moment(stress[k,0],1,1)+moment(stress[k,1],0,2)-moment(stress[k,1],2,0))/D**2
    return M,B+L/50
mr,br=projection(0)
mi,bi=projection(1)
a=mr*mr+mi*mi
omega=(mr*bi-mi*br)/a
r=(mr*br+mi*bi)/a
print('bicubic mr mi br bi omega residual_ratio',*map(float,[mr,mi,br,bi,omega,r]))

check(a>Q('1.798')**2)
check(Q('.53234379')<omega<Q('.53234380'))
check(Q('.00049959')<abs(r)<Q('.00049960'))
check(wiener<Q('2.232'))
check(rms*strain+lap/(50*Q('1.4142'))<Q('2.527'))
check(11*(wiener-amps[0])<12)
check(8*sum(amps[i]*Q(1024,1024-i) for i in range(1,13))<5)

def tube(d):
    m=Q('1.798')
    c=d*(Q('2.527')+3*d/2)
    b=d*Q('1.321')
    return (m*omega-c)/(m+b),(m*omega+c)/(m-b)
for d,lo,hi in [('.001','.16887','.17003'),('.0075','.16516','.17378')]:
    l,u=tube(Q(d))
    check(l>Q(lo)*ph and u<Q(hi)*pl)
    print('Bicubic: if local error <=',d,'then',lo,'< St <',hi)
d=Q('.000277')
_,u=tube(d)
check(d*(Q('2.527')+Q('1.321')*u+3*d/2)<Q('1.798')*abs(r))
print('Bicubic: all exact solutions have local error > 0.000277.')
