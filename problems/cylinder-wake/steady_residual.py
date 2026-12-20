"""Quadrature diagnostics of the full momentum residual for the reconstructed field."""
from steady_bounds import jets
import numpy as np
from numpy.polynomial import Polynomial as Poly
from scipy.sparse import coo_matrix, diags, kron
from scipy.sparse.linalg import spsolve
import sys

def table(x,n):
    # Piecewise quintic Hermite stream function and continuous quadratic pressure
    z,w=np.polynomial.legendre.leggauss(n)
    z,w=(1+z)/2,w/2
    d=np.diff(x)
    pos=(x[:-1,None]+d[:,None]*z).ravel()
    wt=(d[:,None]*w).ravel()
    a=Poly([0,1])
    polys=[(1-a)**3*(1+3*a+6*a*a),a*(1-a)**3*(1+3*a),a*a*(1-a)**3/2]
    polys += [(-1)**j*p(1-a) for j,p in enumerate(polys)]
    pressure=[(1-a)*(1-2*a),4*a*(1-a),a*(2*a-1)]
    def interp(order,p):
        ncol=3*len(x) if p is polys else 2*len(x)-1
        step=3 if p is polys else 2
        val=np.stack([f.deriv(order)(z)*d[:,None]**((j%3 if p is polys else 0)-order)
                      for j,f in enumerate(p)],axis=2)
        i=np.repeat(np.arange(len(pos)),len(p))
        j=(step*np.arange(len(d))[:,None,None]+np.arange(len(p)))+np.zeros_like(val,dtype=int)
        return coo_matrix((val.ravel(),(i,j.ravel())),shape=(len(pos),ncol)).tocsr()
    return pos,wt,[interp(i,polys) for i in range(4)],[interp(i,pressure) for i in range(2)]

def residual(x,t,data,Re,n):
    X,h,A,C=table(x,n)
    T,k,B,D=table(t,n)
    co=data.transpose(2,0,3,1).reshape(len(x)*3,len(t)*3)
    start=x[2*len(x)//3]
    r=np.exp(X[:,None])/2
    smooth=Poly([1,0,0,-10,15,-6])
    length=x[-1]-start
    chi=[np.where(X<start,int(j==0),smooth.deriv(j)((X-start)/length)/length**j)[:,None]
         for j in range(4)]
    def field(i,j):
        from math import comb
        base=r*np.sin(T+j*np.pi/2)
        return base+sum(comb(i,l)*chi[l]*((B[j]@(A[i-l]@co).T).T-base)
                        for l in range(i+1))
    p,q=field(1,0),field(0,1)
    pp,pq,qq=field(2,0),field(1,1),field(0,2)
    radial=(q*(pq-q)-p*(qq+p)-(field(2,1)+field(0,3))/Re)/r**2
    angular=(-q*pp+p*pq+(field(3,0)+field(1,2)-2*(pp+qq))/Re)/r**2
    W=2*h[:,None]*k
    def gram(A,h):
        return A.T@diags(h)@A
    C=[a[:,:-1] for a in C]
    mat=kron(gram(C[1],h),gram(D[0],k))+kron(gram(C[0],h),gram(D[1],k))
    rhs=C[1].T@(W*radial)@D[0]+C[0].T@(W*angular)@D[1]
    pressure=spsolve(mat.tocsc(),-rhs.ravel()/2).reshape(rhs.shape)
    e=(radial+C[1]@pressure@D[0].T)**2+(angular+C[0]@pressure@D[1].T)**2
    print(n,"L2 without pressure",np.sum(W*(radial**2+angular**2))**.5,
          "with pressure",np.sum(W*e)**.5,"core",np.sum((W*e)[X<start])**.5,
          "transition",np.sum((W*e)[X>=start])**.5)

if __name__=="__main__":
    with np.load(sys.argv[1]) as f:
        x,t,psi,Re=f['x'],f['t'],f['psi'],float(f['Re'])
    data=jets(x,t,psi)
    for n in [5,8]:
        residual(x,t,data,Re,n)
