"""First harmonic of the vertical wall functional in radius units."""
from moments import R, Z, check, nodes, weights, samples, jets, modes


def first(x,t,data):
    length=x[6]
    check(R('.26')<length<R('.27') and x[0]==t[0]==0 and abs(t[-1]-R.pi())<R('1e-35'))
    mass=Z(0)
    force=Z(0)
    for i in range(6):
        for j in range(len(t)-1):
            dx,dt,pp,qq=samples(x,t,data,i,j)
            trig=[((t[j]+dt*z).sin(),(t[j]+dt*z).cos()) for z in nodes]
            for wx,z in zip(weights,nodes):
                X=x[i]+dx*z
                h=X/length
                a=1-h**3*(10-15*h+6*h*h)
                b=-30*h**2*(1-h)**2/length
                c=-60*h*(1-h)*(1-2*h)/length**2
                d=-60*(1-6*h+6*h*h)/length**3
                r=X.exp()
                for wt,(sn,cs) in zip(weights,trig):
                    p,q=modes(next(pp)),modes(next(qq))
                    diag=2*sum(q[n]*q[n-1].conjugate()-p[n]*p[n-1].conjugate() for n in range(1,9))
                    mix=sum(q[n]*p[n-1].conjugate()+p[n]*q[n-1].conjugate() for n in range(1,9))
                    w=2*wx*wt*dx*dt
                    force-=w/r*(diag*b*sn-mix*c*cs+
                        (q[1]*(2*b+c)*sn-p[1]*(d+c-2*b)*cs)/50)
                    mass+=w*r*(a*q[1]*sn-(a+b)*p[1]*cs)
    omega=R.pi()*R('.16252196286','2.1e-10')
    check(20*R(10)**18*R('.04')**21/R.fac_ui(21)<R('1e-13'))
    error=R(0,'1e-10')
    lift=force+Z(0,omega)*mass+Z(error,error)
    print("First vertical force",lift,abs(lift))
    check(R('.15707563')<abs(lift)<R('.15707565'))
    check(R(3).sqrt()/(4*R.pi().sqrt())*abs(lift)/omega>R('.075'))
    return lift


if __name__=="__main__":
    from gaussian import refine
    X=R(2)**37
    check(R.pi()*((R('.54')).exp()-1)<3)
    check(R('2.25')*R(3).sqrt()+3*R('6e-8')<4)
    check(R(2).sqrt()*(200*16+100*4*2+10*10*4*2)<7000)
    check(30000/(4*R.pi().sqrt()*X)<R('3.2e-8'))
    check(120000*(R.pi()/3)**R('.25')/X**R('1.5')<R('1e-11'))
    refine(dipoles=True)
    first(*jets("orbit80.npz"))
