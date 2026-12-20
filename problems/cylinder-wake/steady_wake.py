"""Attach a widening Gaussian wake to real Navier-Stokes data before tapering."""
from steady_bounds import jets,bound
from steady_residual import residual
from scipy.special import erf
import numpy as np
import sys

def extend(x,t,psi,Re,A,B,N):
    xx=np.arange(N+1)*x[1]
    r=.5*np.exp(xx[:,None])
    b=B*np.sqrt(Re*r)
    ext=r*np.sin(t)+A*(t/np.pi-erf(b*np.sin(t/2))/erf(b))
    s=np.clip((np.arange(len(x))-75)/30,0,1)[:,None]
    w=s**3*(10-15*s+6*s*s)
    ext[:len(x)]=(1-w)*psi+w*ext[:len(x)]
    return xx,ext

if __name__=="__main__":
    with np.load("steady-flow.npz") as f:
        x,t,psi,Re=f['x'],f['t'],f['psi'],float(f['Re'])
    xx,ext=extend(x,t,psi,Re,.58,.8,270)
    data=jets(xx,t,ext)
    print("radii",.5*np.exp(xx[[75,105,180,270]]))
    for n in [5,8]:
        residual(xx,t,data,Re,n)
    bound(xx,t,data,48,720)
