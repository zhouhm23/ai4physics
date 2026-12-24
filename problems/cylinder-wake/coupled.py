"""Verified projected equations, not a solution of the full PDE."""
from moments import R,Z,coefficients,jets,check
from wall_moment import force
from band_exterior import boxes
from flint import acb_mat
import numpy as np

N=18
ns=range(-N,N+1)
idx=[(s,n) for s in range(3) for n in ns]

def finite(data):
    def get(key,n):
        a=data.get(key+(abs(n),),Z(0))
        return a if n>=0 else a.conjugate()
    def tensor(s,b,c):
        return data.get(('T',s,b,c),Z(0))
    def system(x,w):
        rows=[]
        f=[]
        for s,n in idx:
            def entry(b,j):
                lin=get(('H',s,b),n-j)
                if j==n: lin+=Z(0,n)*w*data.get(('S',s,b),Z(0))
                if abs(n-j)>N: return lin,Z(0)
                non=sum(tensor(s,b,c)*x[c,n-j] for c in range(3))
                return lin,non
            terms=[entry(b,j) for b,j in idx]
            v=get(('M',s),n)
            mass=v+sum(data.get(('S',s,b),Z(0))*x[b,n] for b in range(3))
            rows.append([l+2*t for l,t in terms]+[Z(0,n)*mass])
            f.append(get(('F',s),n)+Z(0,n)*w*v+
                     sum((l+t)*x[k] for k,(l,t) in zip(idx,terms)))
        z=1/(2*data['M',0,1])
        phase={(0,1):z,(0,-1):z.conjugate()}
        rows.append([phase.get(k,Z(0)) for k in idx]+[Z(0)])
        f.append(sum(z*x[k] for k,z in phase.items()))
        return rows,f
    z=np.zeros(len(idx)+1,complex)
    z[-1]=.51
    for _ in range(6):
        J,f=system({k:Z(complex(v)) for k,v in zip(idx,z)},R(float(z[-1].real)))
        z-=np.linalg.solve(np.array(J,complex),np.array(f,complex))
    w=R(float(z[-1].real))
    x={k:Z(complex(v)) for k,v in zip(idx,z)}
    for s,n in idx:
        if n<0:x[s,n]=x[s,-n].conjugate()
        if n==0:x[s,n]=Z(x[s,n].real)
    J,f=system(x,w)
    A=acb_mat(J).inv()
    norm=max(sum(abs(A[i,j]) for j in range(len(f))).upper() for i in range(len(f)))
    residual=max(abs(a).upper() for a in f)
    low=[sum(abs(x[s,n]) for n in ns) for s in range(3)]
    tail=[sum(abs(x[s,n]) for n in ns if abs(n)>=15) for s in range(3)]
    print('frequency, matrix inverse, residual',w,norm,residual)
    print('coefficient sums, edges',low,tail)
    print('sizes',[data['S',s,s] for s in range(3)],'moment',data['M',0,1])
    print('T',max(abs(v).upper() for k,v in data.items() if k[0]=='T'))
    check(norm<30 and residual<R('4e-13'))
    check(all(abs(z)<R('.08') for k,z in data.items() if k[0]=='T'))
    check(all(abs(z)<5 for k,z in data.items() if k[0]=='S'))
    check(abs(data['M',0,1])>R('.19'))
    r=R('1e-10')
    check(abs(w-R('.5105778045548'))<R('5e-13'))
    check((w-r)/R.pi()>R('.16252196282') and (w+r)/R.pi()<R('.16252196289'))
    check(all(a+37*r<b for a,b in zip(low,map(R,['.00017','.00452','.00198']))))
    check(all(a+8*r<R('3e-9') for a in tail))
    check(R(8)*R('.00017')+R('1.5')*(R('.00452')+R('.00198'))<R('.014'))

    return x,w,A,J,f

def bounds():
    r,E,delta=R('1e-10'),R('1e-11'),R(2)**-80
    C=50/(4*R.pi()**2)
    Y=120*C*delta
    Zm=R('3e-21')
    check(Y<R('2e-22') and 13*Y<Zm)
    # Mean map including the wall lifting and the unknown outside spectrum.
    check(4*R.pi()*41**2*50<2e6 and 4*R.pi().sqrt()*41*2*R.pi()<2000)
    check(2e6*(3*delta)**2<1 and R(2).sqrt()*50*delta<R('6e-23'))
    check(8*R(10)**7*(Zm+R('6e-23'))+8*R(10)**6*E**2<R('1e-10'))
    near=121*delta*(84+24*80*R(2).log())
    far=R(2).sqrt()*delta*2000**2
    check(R('1.322')+C*(near+far)+2e6*delta**2<2)
    check((R('1e-10')+2*C*(near+far)+2e6*delta**2)/10<R('.001'))
    # Finite block error and Lipschitz bounds in unscaled residual units.
    edge=R('4e-8')
    check((8+2+2)*R('3e-9')<edge and 3*8*R('3e-9')<R('8e-8'))
    tail=400*(2*Zm*250+2*edge*2*E+281*E**2)
    check(30*(R('4e-13')+300*r*r+tail)<R('.13')*r)
    check(30*(600*r*r+2*tail)<R('.01')*r)
    # High modes
    d=R('.0141')
    check(37*r*12+Zm<d and 37*r*12+Zm<R('5e-8'))
    Q=edge*R('3e-8')
    check(23*(Q+2*d*E+281*E**2)<R('.66')*E)
    check(23*(2*Q+2*(d+R('5e-8'))*E+562*E**2)+102*r*E<R('.67')*E)
    print('Joint contraction < .67; projected frequency / pi in (.16252196282,.16252196289)')

if __name__=='__main__':
    data=jets('orbit80.npz')
    rays=[R(0) for _ in range(68)]
    count=0
    for i,j,(u,s,w),m in boxes('orbit80.npz',73):
        check(u<R('2.25') and m>0)
        rays[j]+=max(R(0),((s*s+w*w/25).sqrt()+5*u*u/9-R('2.97')).upper())*m
        count+=1
    check(count==5440 and all(a<R('.009') for a in rays))
    drag=force(*data)
    print('Wall functional of base',drag,flush=True)
    check(abs(drag+R('1.321675577705'))<R('1e-12'))
    finite(coefficients(*data))
    bounds()
