"""Global high-frequency estimate for a noncompact velocity."""
from nineteen import B, controls, information, phases, jets, check

def gaussian(x,t):
    c=t.cos()
    if t>=B(1):
        # exponentially small on the forward portion, zero on the rear
        z=B(0,'1e-30')
        return [B(1)/2-t/(2*B.pi())+z,z,z-1/(2*B.pi()),z,z,z]
    check(t<B('1.2'))
    s=t.sin()
    a=(x.exp()*B('12.5')).sqrt()
    b=c.sqrt()
    z=a*s/b
    u=a*(1+c*c)/(2*c*b)
    v=a*s*(3-c*c)/(4*c*c*b)
    e=(-z*z).exp()/B.pi().sqrt()
    f=e*(1-2*z*z)
    return [z.erf()/2-t/(2*B.pi()),e*z/2,e*u-1/(2*B.pi()),f*z/4,f*u/2,e*(v-2*z*u*u)]

def matched(x,t,data,i,j,force):
    rows=controls(x,t,data,i,j)
    length=x[80]-x[73]
    xi=x[i].union(x[i+1])
    angle=t[j].union(t[j+1])
    f=lambda z:z**3*(10-15*z+6*z*z)
    z=(xi-x[73])/length
    c=f((x[i]-x[73])/length).union(f((x[i+1]-x[73])/length))
    cp=30*z**2*(1-z)**2/length
    cpp=60*z*(1-z)*(1-2*z)/length**2
    phi,p,q,pp,pq,qq=gaussian(xi,angle)
    new=[c*p+cp*phi,c*q,c*(pq-q)+cp*q,
         c*((qq-pp)/2+p)-cp*p+(cp-cpp/2)*phi,
         c*(pp+qq)/2+cp*p+cpp*phi/2]
    rows[0]=[y+force*z for y,z in zip(rows[0],new)]
    return rows

def verify():
    x,t,data=jets('orbit80.npz')
    grid=phases(32)
    force=B('-1.321675577705','1e-6')
    check(x[73].exp()>26 and x[80].exp()>35 and x[80].exp()<37)
    check(100*B(14)**8*B(-196).exp()<B('1e-30'))
    for i in range(73,80):
        hs=[]
        for j in range(68):
            coeff=matched(x,t,data,i,j,force)
            H=max(((s+w/16).sqrt()+u*125/144).upper()
                  for u,s,w in information(coeff,grid,x[i].exp()))
            hs.append(H)
        check(max(hs)<B('2.19'))
    print("Matched transition: H < 2.19")

if __name__=='__main__':
    verify()
