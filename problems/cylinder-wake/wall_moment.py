from moments import R, check, nodes, weights, samples, jets

def force(x,t,data):
    L=x[6]
    check(R('.26')<L<R('.27') and x[0]==t[0]==0 and abs(t[-1]-R.pi())<R('1e-35'))
    result=R(0)
    for i in range(6):
        for j in range(len(t)-1):
            dx,dt,pp,qq=samples(x,t,data,i,j)
            trig=[((t[j]+dt*z).sin(),(t[j]+dt*z).cos()) for z in nodes]
            for wx,z in zip(weights,nodes):
                X=x[i]+dx*z
                h=X/L
                b=-30*h**2*(1-h)**2/L
                c=-60*h*(1-h)*(1-2*h)/L**2
                d=-60*(1-6*h+6*h*h)/L**3
                inv=(-X).exp()
                for wt,(sine,cosine) in zip(weights,trig):
                    p,q=next(pp),next(qq)
                    diag=q[0]**2-p[0]**2+2*sum(a*a-bb*bb for a,bb in zip(q[1:],p[1:]))
                    mix=q[0]*p[0]+2*sum(a*bb for a,bb in zip(q[1:],p[1:]))
                    result-=2*wx*wt*dx*dt*inv*(
                        diag*b*cosine+mix*c*sine+
                        (q[0]*(2*b+c)*cosine+p[0]*(d+c-2*b)*sine)/50)
    check(20*R(10)**16*R('.04')**21/R.fac_ui(21)<R('1e-14'))
    return result+R(0,'1e-14')

if __name__=='__main__':
    print(force(*jets('orbit80.npz')))
