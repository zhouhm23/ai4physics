"""Mean horizontal force from a smooth test outside the wall correction."""
from wide_wall import B,Z,check,data,bern,arb_mat,acb_mat,evaluation,derivative,block


def force(left,right):
    L=right-left
    from floor_mean import basis,nodes,weights
    x,t,_,u,_=data()
    check(B('.006')<=left and left<right<x[1])
    A=arb_mat([bern((left+v*L)/x[1]) for v in nodes])
    X=[acb_mat(A*m*evaluation(x)[0]) for m in
       (arb_mat([[int(i==j) for j in range(4)] for i in range(4)]),
        derivative(x[1]),derivative(x[1])**2)]
    val=Z(0)
    for j,(a,b) in enumerate(zip(t,t[1:])):
        T=[acb_mat(m.transpose()) for m in basis(t,j)[:3]]
        px=[]
        qt=[]
        for n,row in enumerate(u):
            z=block(row,0,j)
            px.append((X[1]*z*T[0]).entries())
            qt.append((X[0]*z*T[1]).entries())
            if not n:lap=(X[2]*z*T[0]+X[0]*z*T[2]).entries()
        for i,(v,wx) in enumerate(zip(nodes,weights)):
            r=(left+L*v).exp()
            d=-30*v*v*(1-v)**2/L
            dd=-60*v*(1-v)*(1-2*v)/L**2
            for k,(l,wt) in enumerate(zip(nodes,weights)):
                m=16*i+k
                angle=a+(b-a)*l
                s,c=angle.sin(),angle.cos()
                p,q=[z[m] for z in px],[z[m] for z in qt]
                p[0]+=(r-1/r)*s
                q[0]+=(r-2+1/r)*c
                diag=q[0]**2-p[0]**2+2*sum(abs(q[n])**2-abs(p[n])**2 for n in range(1,17))
                mix=q[0]*p[0]+2*sum((p[n]*q[n].conjugate()).real for n in range(1,17))
                val+=2*L*(b-a)*wx*wt*((2*d+dd)*s*(lap[m]+2*s)/50-d*c*diag-dd*s*mix)/r

    return val.real+B(0,"1e-11")


def verify():
    pi=B.pi()
    L=B(".005")
    r=B("1.5e-8")
    F=force(B(".007"),B(".012"))
    G=force(B(".044"),B(".049"))
    H=force(B(".054"),B(".059"))
    print("Uncorrected forces",F,G,H)
    check(abs(H+B("1.238263072"))<B("1e-9"))
    check(abs(F+B("1.388205706"))<B("1e-9") and
          abs(G+B("1.269763481"))<B("1e-9"))
    def norm(l):
        return (pi*(120/(7*l**3)+40/(7*l))).sqrt()
    n=norm(L)
    check(n<20800 and norm(4*L)<2600)
    area=2*pi*L*B(".12").exp()
    check(area<B(".036"))
    check((pi*B(".12").exp()*(2*L+1+10/(7*L))).sqrt()<33)
    check((pi*(720/L**5+4*120/(7*L**3)+4*(120/(7*L**3)+40/(7*L)))).sqrt()<B("2.7e7"))
    check(2/L+3/L**2<121000)
    v=B(".00475")*B(".06").exp()*B(".12")/pi
    check(v<B(".000193"))
    p=area**B(".25")*B("1e-7")+B("2e-21")
    def nonlinear(t):
        return 10400*6*t+121000*(v*v+t*t)
    gap=G-F-2*(nonlinear(p)+B(".02")*B("2.7e7")*p)
    print("Force gap lower",gap)
    check(gap>B(".055"))
    edge=B(".02")*n*n*r
    cost=B(".073")+nonlinear(33*r+B("2e-21"))
    print("Endpoint shift and error",edge,cost)
    check(edge>cost)
    check(2*(1+2/L)*r<B(".000013"))
    check((2*n*n+4*2600**2).sqrt()*r<B(".00046"))
    check(2*r*(33+17+1)<B(".0000016"))
    check(B(2).sqrt()*B(".000013")*v<B("3.6e-9"))
    check(B("16.2")*(B(".00001414")+B("5.11e-7")+B("2e-8")+B("4e-12")+B("3.6e-9"))
          +690*B(".0003")**2<B(".0003"))


if __name__=="__main__":
    verify()
