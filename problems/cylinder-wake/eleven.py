"""Eleventh harmonic from the archive and eighth-mode wall norm."""
from moments import R, Z, check, nodes, weights, samples, jets, modes


def eleven(x,t,data):
    length=x[6]
    check(R('.26')<length<R('.27') and x[0]==t[0]==0 and abs(t[-1]-R.pi())<R('1e-35'))
    mass=R(0)
    force=Z(0)
    for i in range(6):
        for j in range(len(t)-1):
            dx,dt,pp,qq=samples(x,t,data,i,j)
            trig=[((t[j]+dt*z).sin(),(t[j]+dt*z).cos()) for z in nodes]
            for wx,z in zip(weights,nodes):
                X=x[i]+dx*z
                h=X/length
                b=-30*h**2*(1-h)**2/length
                c=-60*h*(1-h)*(1-2*h)/length**2
                r=X.exp()
                for wt,(sn,cs) in zip(weights,trig):
                    p,q=modes(next(pp)),modes(next(qq))
                    diag=sum(q[n]*q[11-n]-p[n]*p[11-n] for n in range(3,9))
                    mix=sum(q[n]*p[11-n] for n in range(3,9))
                    mass+=2*wx*wt*dx*dt*(abs(p[8])**2+abs(q[8])**2)
                    w=2*wx*wt*dx*dt
                    force-=w/r*(diag*b*sn-mix*c*cs)
    check(20*R(10)**18*R('.04')**21/R.fac_ui(21)<R('1e-18'))
    check(abs(force)>R('3.77e-13') and mass.sqrt()<R('8.38e-10'))
    bound=abs(force)-R('2e-18')-400*mass.sqrt()*R("1.8e-7")
    print("Base vertical harmonic, wall norm, lower bound without high-high returns",
          abs(force),mass.sqrt(),bound)
    check(bound>R('3e-13'))


if __name__=="__main__":
    eleven(*jets("orbit80.npz"))
