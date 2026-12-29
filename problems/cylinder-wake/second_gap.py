"""Mean sine tests inside the second mesh interval."""
from wide_data import B,Z,check,data,acb_mat,block
from floor_mean import basis,nodes,weights


def sample():
    x,t,_,core,_=data()
    h=x[2]-x[1]
    X=[acb_mat(a) for a in basis(x,1)]
    for j,(a,b) in enumerate(zip(t,t[1:])):
        T=[acb_mat(m.transpose()) for m in basis(t,j)]
        px=[]
        qt=[]
        for n,row in enumerate(core):
            z=block(row,1,j)
            px.append((X[1]*z*T[0]).entries())
            qt.append((X[0]*z*T[1]).entries())
            if not n:lap=(X[2]*z*T[0]+X[0]*z*T[2]).entries()
        for i,(v,wx) in enumerate(zip(nodes,weights)):
            r=(x[1]+h*v).exp()
            for k,(l,wt) in enumerate(zip(nodes,weights)):
                m=16*i+k
                angle=a+(b-a)*l
                s,c=angle.sin(),angle.cos()
                p,q=[z[m] for z in px],[z[m] for z in qt]
                p[0]+=(r-1/r)*s
                q[0]+=(r-2+1/r)*c
                diag=(q[0]**2-p[0]**2).real+2*sum(abs(q[n])**2-abs(p[n])**2 for n in range(1,17))
                mix=(q[0]*p[0]).real+2*sum((p[n]*q[n].conjugate()).real for n in range(1,17))
                yield h,r,v,angle,2*h*(b-a)*wx*wt/r**2,lap[m].real+2*s,diag,mix,p[0].real,q[0].real


def test():
    ns=(3,4)
    fs=[B(0)]*len(ns)
    for h,r,v,t,w,lap,d,m,p,q in sample():
        z=2*v-1
        b=(1-z*z)**3
        a=-12*z*(1-z*z)**2/h
        u=24*(1-z*z)*(5*z*z-1)/h**2
        for i,k in enumerate(ns):
            s,c=(k*t).sin(),(k*t).cos()
            fs[i]+=w*(lap*(u-k*k*b)*s/50-d*(a-b)*k*c+m*(-k*k*b+2*a-u)*s)
    a,b=fs
    print(fs)
    check(a<B("-.1495") and b>B(".12203"))
    # b_f velocity increments in dx dt
    R=B(".45")*B(".129")*B(".00029")
    T=B(".45")*B(".000374")
    v=B(".00475")*B(".129").exp()*B(".258")/B.pi()
    check(1/(B(".064")**2)*24+9+128<B(6010))
    check(1/(B(".064")**2)*24+16+128<B(6020))
    loss=260*(2*(B(".292")*T+B(".025")*R)+R*R+T*T)+6020*(B(".025")*T+B(".292")*R+R*T)
    loss+=4000*v*v+B("1e-8")
    print("loss",loss)
    check(loss<B(".082"))


if __name__=="__main__":
    test()
