from wide_data import acb_mat, data, evaluation, derivative, block, check, B
from wide_core import controls,bases


def bounds(i0=0):
    check(i0 in (0,1))
    x,t,_,core,_=data()
    H=x[i0+1]-x[i0]
    X=acb_mat(evaluation(x)[i0])
    D=acb_mat(derivative(H))
    tr=B(0)
    U=N=B(0)
    speed=[B(0)]*17
    strain=[B(0)]*17
    l2=B(0)
    for j,(a,b,T) in enumerate(zip(t,t[1:],evaluation(t))):
        F=acb_mat(derivative(b-a).transpose())
        T=acb_mat(T.transpose())
        base=bases(x[i0],x[i0+1],a,b)
        tot=rad=ang=B(0)
        for n,row in enumerate(core):
            z=block(row,i0,j)
            tab=controls(z,X,T,D,F)
            if not n:
                tab=[[v+w for v,w in zip(u,o)] for u,o in zip(tab,base)]
            vel=max((abs(p).upper()**2+abs(q).upper()**2).sqrt().upper() for p,q,*_ in tab)
            st=max((abs(f).upper()**2+abs(g).upper()**2).sqrt().upper() for p,q,f,g,_ in tab)
            m=1 if not n else 2
            rad+=m*max(abs(q).upper() for p,q,*_ in tab)**2

            ang+=m*max((abs(f+q).upper()*abs(a.union(b).sin()).upper()+abs(p).upper()*abs(a.union(b).cos()).upper())**2 for p,q,f,g,w in tab)

            speed[n]=max(speed[n],vel)
            strain[n]=max(strain[n],st)
            tot+=vel**2*(1 if not n else 2)
            if n%2==0 and j in (0,53):
                edge=max(abs(2*u[4]).upper() for u in
                         controls(z,X,T,D,F)[(0 if j==0 else 3)::4])
                tr+=(1 if not n else 2)*edge**2
        U+=2*(b-a)*rad

        N+=2*(b-a)*ang

        l2+=2*H*(b-a)*tot
    print("speed",list(map(float,speed)))
    print("strain",list(map(float,strain)))
    print("rad,ang",*[float(u.sqrt()) for u in [U,N]])
    if i0:
        check(U.sqrt()<B(".179") and N.sqrt()<B("2.35"))
        check(tr.sqrt()<B(".0000083") and strain[0]<B("3.53"))
        return
    check(speed[1]<B(".048") and sum(speed[2:])<B(".0042"))
    check(U.sqrt()<B(".061") and N.sqrt()<B("1.36"))
    check(tr.sqrt()<B(".0000051"))
    check(sum(speed[1:])<B(".052") and speed[0]<B(".6"))
    check((2*sum(v*v for v in speed[1:])).sqrt()<B(".074"))
    check(strain[0]<B("5.17") and strain[0]+2*sum(strain[1:])<B("6.1"))
    print(tr.sqrt(),l2.sqrt())

if __name__=="__main__":
    bounds()
