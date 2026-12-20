"""Exploratory cylinder wake, diameter units. No validated arithmetic."""
import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from scipy.sparse import diags,eye,kron,bmat,csr_matrix
from scipy.sparse.linalg import splu,eigs,LinearOperator

import sys
from time import perf_counter
tic=perf_counter()
def log(*x):
    print(round(perf_counter()-tic,2),*x,flush=True)

def fd(n,L,q,bend=0.,parity=None):
    k=np.arange(n+1)
    x=L*k/n
    if bend:
        x=x-bend*np.sin(x)
    A=np.zeros((n+1,n+1))
    for i in k:
        if parity:
            j=np.arange(i-2,i+3)
            jj=np.where(j<0,-j,np.where(j>n,2*n-j,j))
            u=np.where(j<0,-x[jj],np.where(j>n,2*L-x[jj],x[jj]))
        else:
            j=jj=np.clip(i-2,0,n-4)+np.arange(5)
            u=x[j]
        coef=np.linalg.solve(((u-x[i])**np.arange(5)[:,None]),np.eye(5)[q]*[1,1,2,6,24][q])
        np.add.at(A[i],jj,coef*np.where(j==jj,1,parity or 1))
    return x,csr_matrix(A)

class Grid:
    def __init__(self,N,M,R):
        self.N,self.M,self.R=N,M,R
        self.x,d1=fd(N,np.log(2*R),1)
        self.t,dt=fd(M,np.pi,1,.68,-1)
        self.r=np.repeat(.5*np.exp(self.x),M+1)
        self.far=self.r*np.tile(np.sin(self.t),N+1)
        self.n=len(self.r)
        self.X=kron(d1,eye(M+1),format='csr')
        self.Y=self.X-2*eye(self.n)
        self.XX=kron(fd(N,np.log(2*R),2)[1],eye(M+1),format='csr')
        self.I=eye(self.n,format='csr')
        self.mesh=(N+1,M+1)
        self.wall=np.arange(M+1)
        self.outer=self.wall+N*(M+1)
        self.ends=np.r_[0:self.n:M+1,M:self.n:M+1]
        self.ops=[]
        for p in [-1,1]:
            T=kron(eye(N+1),fd(M,np.pi,1,.68,p)[1],format='csr')
            Lap=self.XX+kron(eye(N+1),fd(M,np.pi,2,.68,p)[1],format='csr')
            self.ops.append((T,Lap,Lap-4*self.X+4*self.I))
        h=self.x[1]
        self.filter=kron(fd(N,np.log(2*R),4)[1],eye(M+1),format='csr')*(h**3/16)
        self.filter=diags(self.r*np.minimum(1, (self.r-.5)**2))@self.filter
    def system(self,u,Re,even=False):
        psi,z=np.split(u,2)
        X,Y,I=self.X,self.Y,self.I
        T0=self.ops[0][0]
        T,L,H=self.ops[int(even)]
        a=diags(T0@psi)@Y-diags(X@psi)@T
        b=diags(Y@z)@T-diags(T0@z)@X
        c=H/Re-self.filter
        if not even:
            res=np.r_[L@psi-z,(a-c)@z]
        else:
            res=None
        J=bmat([[L,-I],[b,a-c]],format='lil')
        weights=np.r_[np.zeros(self.n),self.r**2]
        for idx,K,offset,target in [
                (self.wall,I,0,0),(self.wall+self.n,X,0,0),
                (self.outer,X,0,0 if even else self.far[self.outer]),
                (self.outer+self.n,Y,self.n,0)]:
            rows=idx%self.n
            J[idx,:]=0
            J[idx,offset:offset+self.n]=K[rows,:]
            if not even: res[idx]=(K@u[offset:offset+self.n])[rows]-target
            weights[idx]=0
        if not even:
            ids=np.r_[self.ends,self.ends+self.n]
            J[ids,:]=0
            J[ids,ids]=1
            res[ids]=u[ids]
        else:
            row=self.outer[0]
            J[row,:]=0
            t=self.t
            dw=np.diff(t)
            avg=np.r_[dw,0]+np.r_[0,dw]
            J[row,self.n:]=avg@Y[self.wall,:]
        return J.tocsc(),res,weights
    def steady(self,u,Re):
        if u is None:
            psi=self.far*(1-.5/self.r)**2
            u=np.r_[psi,self.ops[0][1]@psi]
        for j in range(15):
            J,f,_=self.system(u,Re)
            e=np.max(abs(f))
            if e<1e-7:break
            u=u-splu(J).solve(f)
        log("steady",Re,j,e,np.max(abs(u)))
        if e>1e-5: raise ValueError("Newton failed")
        return u
    def eig(self,u,Re):
        J,_,w=self.system(u,Re,True)
        shift=.74j
        lu=splu(J+diags(shift*w))
        op=LinearOperator(J.shape,lambda x: -lu.solve(w*x),dtype=complex)
        a=eigs(op,k=3,ncv=14,return_eigenvectors=False,tol=1e-8,v0=np.ones(len(w)))
        s=shift+1/a
        log("sigma",Re,s,"St",s[-1].imag/(2*np.pi))
        return s[-1]

if __name__=="__main__":
    N,M,R=map(int,sys.argv[1:4])
    g=Grid(N,M,R)
    u=None
    for Re in [10,25,46,48]:
        u=g.steady(u,Re)
        if Re==46: s1=g.eig(u,Re)
        if Re==48: s2=g.eig(u,Re)
    guess=46-2*s1.real/(s2.real-s1.real)
    log("secant",guess)
    u=g.steady(u,guess)
    g.eig(u,guess)
    if len(sys.argv)>4: np.savez(sys.argv[4],x=g.x,t=g.t,psi=u[:g.n].reshape(g.mesh),Re=guess)
