"""Exact local envelope on the 12-mode solenoidal wake in low.md."""
import numpy as np
from low_solenoidal import z,elevated,D,check

# Q=1e5 lattice for every velocity and derivative component.
Q=10**5
check(D%Q==0)
U=elevated(z,1)*(49*14)
V=-elevated(z,0)*(99*8)
check(np.max(abs(U))<=2*D and np.max(abs(V))<=2*D)
check(not U[:,:,0,:,:,1].any() and not V[:,:,0,:,:,1].any())

def rounded(a,b):
    # Nearest signed value, error <= 1/2 unit.
    w=D//Q*b
    return (a+w//2)//w

def deriv(a,axis):
    dif=np.diff(a,axis=axis)
    b=np.stack([i*np.take(dif,max(i-1,0),axis=axis)
          +(3-i)*np.take(dif,min(i,2),axis=axis) for i in range(4)],axis=axis)
    check(12*D*99+D<2**63)
    return rounded(b*(99 if axis==0 else 49),14 if axis==0 else 8)

def root_up(b):
    # Floating point only suggests candidates; the inequality uses integers.
    c=np.sqrt(b).astype(np.int64)+1
    check(c.min()>=0 and c.max()<2**31 and (c*c>=b).all())
    return c

def envelope(*vec):
    # Entries are in half lattice units, error <=1 per component.
    check(all(abs(w).max()<10**8 for w in vec))
    mag=root_up(sum(((abs(w)+1)**2).sum(axis=-1) for w in vec))
    return 2*mag.sum(axis=2)-mag[:,:,0]

ux,uy,vx=deriv(U,0),deriv(U,1),deriv(V,0)
speed=envelope(2*rounded(U,1),2*rounded(V,1))
strain=envelope(2*ux,uy+vx)
spin=envelope(uy-vx)
scale=2*Q
check(max(speed.max(),strain.max(),spin.max())<2*scale)
# sqrt(s^2 + w^2/25) + 5/9 * |U|^2
bound=9*scale*root_up(25*strain**2+spin**2)+25*speed**2
den=45*scale**2
print('maxima in units of 1/200000',speed.max(),strain.max(),spin.max())
print('joint upper bound',int(bound.max()),'/',den)
check(int(bound.max())*100 < 204*den)
