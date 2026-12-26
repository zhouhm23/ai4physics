"""Exact spline data for an unbounded-domain trial."""
from floor_mean import basis, nodes
from probe_bound import B, Z, I, arb_mat, np, check
from flint import acb_mat, acb_poly, ctx

ctx.prec=112


def bern(z):
    return [(1-z)**3,3*z*(1-z)**2,3*z*z*(1-z),z**3]


def evaluation(grid):
    k=[0,5,10,15]
    left=arb_mat([bern(nodes[j]) for j in k]).inv()
    out=[]
    for j in range(len(grid)-1):
        a=basis(grid,j)[0]
        out.append(left*arb_mat([[a[i,l] for l in range(4)] for i in k]))
    return out


def derivative(h):
    return arb_mat([[((3-i)*((j==i+1)-(j==i))+i*((j==i)-(j==i-1)))/h
                     for j in range(4)] for i in range(4)])


def data():
    with np.load("wide480.npz") as f:
        x,t,y=[list(map(B,map(float,f[k]))) for k in ("x","t","shell")]
        a=f["a"]
    check(a.shape==(17,14521) and abs(a).max()<100 and not a[0].imag.any())
    check(len(x)==179 and len(t)==55 and len(y)==85 and x[0]==t[0]==0)
    x[-1]=y[0]=B(60).log()
    y[-1]=B(480).log()
    t[-1]=B.pi()
    for g in (x,t,y):
        check(all(B(".005")<r-l<B(".15") for l,r in zip(g,g[1:])))
    def convert(z):
        return [[Z(float(v.real),float(v.imag)) for v in row] for row in z]
    def pad(rows,n):
        return [[row[0] if n%2 else Z(0),*row,row[-1] if n%2 else Z(0)] for row in rows]
    core=[]
    shell=[]
    for n,f in enumerate(a):
        c=convert(f[:179*55].reshape(179,55))
        core.append(pad([[Z(0)]*55]*2+c,n))
        gamma=Z(float(f[-1].real),float(f[-1].imag)) if n%2 else Z(0)
        v=[v+gamma for v in c[-1]]
        d=[b+(y[1]-y[0])*((r-l)/(x[-1]-x[-2])+I*n*B(".53")*20*b)
           for b,r,l in zip(v,c[-1],c[-2])]
        shell.append(pad([v,d]+convert(f[179*55:-1].reshape(85,55)),n))
    return x,t,y,core,shell


def block(z,i,j):
    return acb_mat([row[j:j+4] for row in z[i:i+4]])


def core_stress(x,t,core):
    rule=[B.legendre_p_root(7,i,weight=True) for i in range(7)]
    W=[w*v/4 for _,w in rule for _,v in rule]
    A=arb_mat([bern((1+p)/2) for p,w in rule])
    def axes(g):
        return [(acb_mat(A*m),acb_mat(A*derivative(b-a)*m))
                for m,a,b in zip(evaluation(g),g,g[1:])]
    X,T=axes(x),axes(t)
    total=B(0)
    for i,(a,b) in enumerate(zip(x,x[1:])):
        for j,(c,d) in enumerate(zip(t,t[1:])):
            p,q=[],[]
            for z in core[:0:-1]:
                u=block(z,i,j)
                p.append((X[i][1]*u*T[j][0].transpose()).entries())
                q.append((X[i][0]*u*T[j][1].transpose()).entries())
            row=B(0)
            for wt,P,Q in zip(W,zip(*p),zip(*q)):
                plus=acb_poly([v+I*w for v,w in zip(P,Q)])
                minus=acb_poly([v-I*w for v,w in zip(P,Q)])
                row+=wt*sum(abs(v)**2 for f in (plus,minus) for v in (f*f).coeffs()[:16])
            total+=(b-a)*(d-c)*(-2*a).exp()*row
        if i%20==0:print("radial",i,total.sqrt(),flush=True)
    return total.sqrt()


if __name__=="__main__":
    x,t,y,c,s=data()
    Q=core_stress(x,t,c)
    print(Q)
    check(Q<B(".00001413"))
