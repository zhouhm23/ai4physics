"""Validate a radial energy inequality for a sup-norm ball of velocities."""
from steady_wake import extend
from steady_bounds import bound,jets
from flint import arb as B
import numpy as np

with np.load("steady-flow.npz") as f:
    x,t,psi,Re=f["x"],f["t"],f["psi"],float(f["Re"])
xx,ext=extend(x,t,psi,Re,.58,.8,270)
columns=[[] for _ in t[:-1]]
def record(i,j,u,s,w):
    if len(columns[j])!=i:
        raise ArithmeticError("cell order")
    columns[j].append((u,s,w))
bound(xx,t,jets(xx,t,ext),48,720,record)
grid=list(map(B,xx))
def test(k,tau,d,e):
    tau,d,e=map(B,(tau,d,e))
    h=d*(1+tau*tau).sqrt()
    def coeff(u,s,w):
        return (48/(1-e))*(tau*k*B(".72")-((tau*w)**2+s*s).sqrt()
               -12*((tau*(u+d)+h)**2+h*h/e))
    if not coeff(B(1),0,0)>0: return False
    for col in columns:
        if len(col)!=270: raise ArithmeticError("missing cells")
        diag=None
        for i,(u,s,w) in enumerate(col):
            b=coeff(u,s,w)
            if i>=96:
                if not b>0: return False
                continue
            dx=grid[i+1]-grid[i]
            V=(b*(2*grid[i].union(grid[i+1])).exp()/4).lower()
            if V>0:
                l=V.sqrt()
                c=l/(l*dx).tanh()
                g=l/(l*dx).sinh()
            elif V<0:
                l=(-V).sqrt()
                if not l*dx<3: return False
                c=l/(l*dx).tan()
                g=l/(l*dx).sin()
            else:
                c=g=1/dx
            if diag is None:
                diag=c
            else:
                pivot=diag+c
                if not pivot>0: return False
                diag=(c-g*g/pivot).lower()
        if not diag>0: return False
    return True


cases=[(10,'.23','.004','.02'),(11,'.21','.012','.05'),
       (12,'.19','.02','.08'),(14,'.19','.035','.12'),(17,'.19','.06','.17')]
for case in cases:
    if not test(*case):
        raise ArithmeticError(case)
    print('Certified k, tau, radius, epsilon',case)
