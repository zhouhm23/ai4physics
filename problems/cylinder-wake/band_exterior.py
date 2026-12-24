"""Bernstein bounds on the harmonics of an exterior cylinder stream function."""
import sys
from steady import np,fd
from steady_bounds import arb as B,herm,trans,deriv,hull

def jets(file):
    with np.load(file) as f:
        check(f['x'].shape==(9,11178) and f['u'].shape==(11178,))
        check(tuple(f[k].item() for k in ('N','M','R'))==(80,68,18))
        n,m,R=(int(f[k]) for k in ('N','M','R'))
        a=f['x'][:,:((n+1)*(m+1))].copy()
        a[0]+=f['u'][:a.shape[1]]
    a=(2*a).reshape(len(a),n+1,m+1)
    check(np.isfinite(a).all() and not a[0].imag.any())
    x=fd(n,np.log(2*R),1)[0]
    t=fd(m,np.pi,1,.68,-1)[0]
    xx=[np.eye(n+1)]+[fd(n,x[-1],i)[1] for i in (1,2)]
    rows=[]
    for k,w in enumerate(a):
        parity=1 if k%2 else -1
        tt=[np.eye(m+1)]+[fd(m,np.pi,i,.68,parity)[1] for i in (1,2)]
        y=np.array([[(T@(X@w).T).T for T in tt] for X in xx])
        y[:2,:,0,:]=0
        y[:,k%2::2,:,[0,-1]]=0
        check(np.isfinite(y).all())
        rows.append(y.real)
        if k: rows.append(y.imag)
    return list(map(B,x)),list(map(B,t[:-1]))+[B.pi()],np.array(rows)

def check(x):
    if not x: raise ArithmeticError('box check')

def boxes(file):
    x,t,data=jets(file)
    check(x[0]==0 and t[0]==0 and all(a<b for grid in (x,t) for a,b in zip(grid,grid[1:])))
    check(x[-1].exp()<41)
    start=(len(x)-1)*2//3
    length=x[-1]-x[start]
    jet=np.vectorize(lambda z:B(float(z)),otypes=[object])(data)
    for i in range(len(x)-1):
        dx=x[i+1]-x[i]
        xi=x[i].union(x[i+1])
        r=xi.exp()
        if i>=start:
            z=(xi-x[start])/length
            f=lambda z:1-z**3*(10-15*z+6*z*z)
            chi=f((x[i]-x[start])/length).union(f((x[i+1]-x[start])/length))
            cp=-30*z*z*(1-z)**2/length
            cpp=-60*z*(1-z)*(1-2*z)/length**2
        for j in range(len(t)-1):
            dt=t[j+1]-t[j]
            env=[]
            for k,y in enumerate(jet):
                raw=[[y[l%3,m%3,i+l//3,j+m//3] for m in range(6)] for l in range(6)]
                a=trans([herm(row,dx) for row in trans([herm(row,dt) for row in raw])])
                ax=trans(deriv(trans(a),dx))
                at=deriv(a,dt)
                p,q=hull(ax),hull(at)
                pp,pq,qq=hull(deriv(trans(ax),dx)),hull(deriv(ax,dt)),hull(deriv(at,dt))
                if i>=start:
                    angle=t[j].union(t[j+1])
                    b,d=(r*angle.sin(),r*angle.cos()) if k==0 else (B(0),B(0))
                    dif=hull(a)-b
                    pp=(1-chi)*b+chi*pp+2*cp*(p-b)+cpp*dif
                    pq=(1-chi)*d+chi*pq+cp*(q-d)
                    qq=-(1-chi)*b+chi*qq
                    p=(1-chi)*b+chi*p+cp*dif
                    q=(1-chi)*d+chi*q
                env.append([(abs(p).upper()**2+abs(q).upper()**2).sqrt()/r.lower(),
                    (abs(pq-q).upper()**2+abs((qq-pp)/2+p).upper()**2).sqrt()/r.lower()**2,
                    abs(pp+qq).upper()/(2*r.lower()**2)])
            def add(v):
                return v[0]+2*sum((a*a+b*b).sqrt() for a,b in zip(v[1::2],v[2::2]))
            primitive=lambda y:(2*y-1)*(2*y).exp()/4
            yield i,j,[add(v) for v in zip(*env)],primitive(x[i+1])-primitive(x[i])


def certify(file):
    rays=[B(0) for _ in range(68)]
    count=0
    for i,j,(u,s,w),mass in boxes(file):
        check(u<B('1.73') and mass>0)
        h=(s*s+w*w/25).sqrt()+5*u*u/9
        rays[j]+=max(B(0),(h-B('2.43')).upper())*mass
        count+=1
    check(count==5440 and all(y<B('0.01681') for y in rays))
    print('Verified speed < 1.73, radial excess < 0.01681, cells',count)

    # Joint map with arbitrary small changes of the low time modes.
    delta=B(2)**-40
    C=1/(4*B.pi()**2*B('0.02'))
    check(3*B.pi()*41**2*50<800000 and 800000*(3*delta)**2<10)
    check(3*B.pi().sqrt()*41*2*B.pi()<1500)
    Y=C*12*delta*20
    check(Y<B('3e-10'))
    E,Q,D=B('3e-5'),B('1e-6'),B('0.00025')
    L=40*B(2).log()
    near=100*delta*(140+88*L+16*L**2)
    check(near>100*delta*(84+24*L))
    far=B(2).sqrt()*delta
    check(5+C*(near+far*(1500**2+4*B.pi()**2*(200**2+4*E**2)))<B('5.001'))
    check(C*(2*near+far*4*B.pi()**2*8*E**2)/10<B('0.001'))
    check(23*(Q+4*(Y+D)*E+281*E**2)<E)
    check(23*(8*Y+4*D+562*E)<B('0.412'))
    check(23+30*23*(4*(Y+D)+281*E)<30)
    print('Verified joint contraction < 0.412')

if __name__=='__main__':
    certify(sys.argv[1] if len(sys.argv)>1 else 'orbit80.npz')
