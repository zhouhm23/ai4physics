"""Interval bounds for the windowed convected harmonics."""
from functools import reduce
from wide_core import B,Z,I,acb_mat,check,data,evaluation,derivative,block,height,cap


def hull(m):
    return reduce(lambda a,b:a.union(b),m.entries())


def cutoff(a,b):
    if b<B(240).log():return B(1),B(0),B(0)
    return B(".5",".5"),B("-1.5","1.5"),B(0,13)


def verify():
    _,t,x,_,shell=data()
    T=[acb_mat(m.transpose()) for m in evaluation(t)]
    F=[acb_mat(derivative(d-c).transpose()) for c,d in zip(t,t[1:])]
    total=worst=B(0)
    for i,(a,b,X) in enumerate(zip(x,x[1:],evaluation(x))):
        X=acb_mat(X)
        D=acb_mat(derivative(b-a))
        r=a.union(b).exp()
        h,k,l=cutoff(a,b)
        for j,(c,d) in enumerate(zip(t,t[1:])):
            s=c.union(d).sin()
            co=c.union(d).cos()
            V=[]
            U=[B(0)]*5
            for n,row in enumerate(shell):
                A=X*block(row,i,j)*T[j]
                P,Q=D*A,A*F[j]
                u,p,q,pp,pq,qq=map(hull,(A,P,Q,D*P,P*F[j],Q*F[j]))
                if not n:
                    u+=(-2+1/r)*s
                    p-=s/r
                    q+=(-2+1/r)*co
                    pp+=s/r
                    pq-=co/r
                    qq-=(-2+1/r)*s
                z=-I*n*B(".53")*r
                v=k+h*z
                pp=h*pp+2*v*p+(l+2*k*z+h*(z+z*z))*u
                pq=h*pq+v*q
                p,q,qq=h*p+v*u,h*q,h*qq
                fields=[p/r,q/r,(pq-q)/r**2,((qq-pp)/2+p)/r**2,(pp+qq)/2/r**2]
                if not n:
                    fields[0]+=s
                    fields[1]+=co
                values=[abs(y).upper() for y in fields]
                V.append((values[0]**2+values[1]**2).sqrt())
                U=[v+(2 if n else 1)*w for v,w in zip(U,values)]
            H=height(U)
            if H>worst:
                worst=H
                where=i,j
            total+=4*(d-c)*(b-a)*(2*b).exp()*sum(
                sum(V[m]*V[n-m] for m in range(n-16,17))**2 for n in range(17,33))
    check(worst<B("1.079") and total.sqrt()<B("3.55e-10"))
    print("H",worst,where,"Q",total.sqrt())


if __name__=="__main__":
    verify()
