"""Velocity carried by a mean force in the Re=100 exterior problem.
NumPy evaluation is diagnostic. The coordinate theorem is in wake.md.
"""
import numpy as np
from scipy.special import erf

NU = .02


def profiles(x, y):
    """Return the horizontal-force stream function and heat kernel (r>0)."""
    x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
    if np.any((x == 0) & (y == 0)):
        raise ValueError('profiles require positive radius')
    length = np.where(x > 0, x, 1.)
    arg = y / np.sqrt(4*NU*length)
    gaussian = np.where(x > 0, np.exp(-arg*arg)/np.sqrt(4*np.pi*NU*length), 0.)
    # On the rear branch combine the two angle jumps analytically.
    psi = np.where(x > 0, erf(arg)/2 - np.arctan2(y, x)/(2*np.pi),
                   np.arctan2(y, -x)/(2*np.pi))
    return psi, gaussian


def wake(x, y, drag, lift=0., start=26., stop=36.):
    """Stream function and Cartesian disturbance, signed forces on the fluid."""
    x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
    if not 1 <= start < stop:
        raise ValueError('expected 1 <= start < stop')
    r = np.hypot(x, y)
    psi, heat = profiles(x, y)
    psi = drag*psi - lift*np.log(r/start)/(2*np.pi)
    u = drag*heat - (drag*x + lift*y)/(2*np.pi*r**2)
    v = drag*heat*y/(2*np.where(x > 0, x, 1.)) + (lift*x - drag*y)/(2*np.pi*r**2)
    length = np.log(stop/start)
    z = np.clip(np.log(r/start)/length, 0., 1.)
    a = z**3*(10-15*z+6*z*z)
    d = 30*z*z*(1-z)**2/length
    return a*psi, a*u+d*y*psi/r**2, a*v-d*x*psi/r**2


def check():
    for a,b in ((1,0),(0,1),(-1.321675577705,0.3)):
        t = np.linspace(-np.pi,np.pi,4096,endpoint=False)
        for r in (1.,26.,31.,36.,64.,256.):
            c,s = np.cos(t),np.sin(t)
            x,y = r*c,r*s
            p,u,v = wake(x,y,a,b)
            if r == 1 and (np.max(abs(u))+np.max(abs(v)) != 0):
                raise ArithmeticError('no-slip')
            flux = r*2*np.pi*np.mean(u*c+v*s)
            circulation = r*2*np.pi*np.mean(v*c-u*s)
            if abs(flux)>1e-10 or (r>=36 and abs(circulation-b)>1e-10):
                raise ArithmeticError('circle integral')
            h=1.e-4
            def diff(i,j):
                return (wake(x+i*h,y+j*h,a,b)[0]-wake(x-i*h,y-j*h,a,b)[0])/(2*h)
            if np.max(np.hypot(diff(0,1)-u,-diff(1,0)-v))>1e-6:
                raise ArithmeticError('curl')
    print('Numerical checks passed: no-slip, flux, circulation, curl.')
    for x in (36.,64.,256.,1024.):
        print(x,1+wake(x,0.,-1.321675577705)[1])


if __name__=='__main__':
    check()
