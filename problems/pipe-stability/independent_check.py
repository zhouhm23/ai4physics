import json, numpy as np
from pathlib import Path
d=json.loads(Path(__file__).with_name("trial.json").read_text())
k=float(__import__("fractions").Fraction(d["k"]))
def coeff(name):
 from fractions import Fraction
 return np.array([float(Fraction(a))+1j*float(Fraction(b)) for a,b in d[name]])
A,B=coeff("A"),coeff("B")

def poly(c,r):
 return sum(c[j]*r**j for j in range(len(c)))
def deriv(c):
 return np.array([j*c[j] for j in range(1,len(c))])

def field(x,y,z):
 r=np.sqrt(x*x+y*y)
 th=np.arctan2(y,x)
 a=poly(A,r)*np.exp(1j*(2*th+k*z))
 b=poly(B,r)*np.exp(1j*k*z)
 Da=.5*poly(deriv(A),r)+np.divide(poly(A,r),r,out=np.zeros_like(a),where=r>0)
 Db=.5*poly(deriv(B),r)
 w=1j/k*(Da+Db)*np.exp(1j*(th+k*z))
 return np.array([((a+b)/2).real,((a-b)/(2j)).real,w.real])

# Cartesian tensor quadrature over square, retaining disk.
nodes,weights=np.polynomial.legendre.leggauss(8)
# piecewise cells don't align with disk; use polar quadrature with independent finite differences
x,w=np.polynomial.legendre.leggauss(32)
r=(x+1)/2; w=w/2
nth=16
th=np.arange(nth)*2*np.pi/nth
nz=4
zz=np.arange(nz)*2*np.pi/(k*nz)
R,T,Z=np.meshgrid(r,th,zz,indexing="ij")
X=R*np.cos(T); Y=R*np.sin(T)
coords=[X,Y,Z]
wt=w[:,None,None]*R / (nth*nz)
h=1e-5
u=field(*coords)
E=0.; divergence=0.
for j in range(3):
 ds=[]
 for step,fac in [(h,8),(-h,-8),(2*h,-1),(-2*h,1)]:
  cp=[c.copy() for c in coords]
  cp[j]+=step
  ds.append(fac*field(*cp))
 du=sum(ds)/(12*h)
 divergence=divergence+du[j]
 E+=np.sum(wt*du*du)
div=float(np.max(np.abs(divergence)))
assert div<1e-5
P=abs(2*np.sum(wt*R*((np.cos(T)*u[0]+np.sin(T)*u[1])*u[2])))
print("independent finite-difference quotient",E/P)
print("max divergence",div)
print("wall max",np.max(np.abs(field(np.cos(T[0]),np.sin(T[0]),Z[0]))))
assert abs(E/P-81.5198126584)<1e-6
